"""Point-mutation entries of AMRFinderPlus, CARD and PointFinder: parsing, reference check,
numbering and liftover.

Step 1 of the mutation module: the logic of the validated probe (v3) moved into the package
unchanged, so that a run on the pinned profile reproduces the probe's numbers. Content changes
(strand from sequence only, CDS start check, ties, outliers, two-level liftover, relational
tables) follow as separate, individually tested steps.

  python -m argeement mutations --amrfinder DIR --card DIR --pointfinder DIR --out DIR

DIR for amrfinder: the database directory (AMRProt.fa, AMRProt-mutation.tsv, AMR_DNA-<taxgroup>.tsv
and the AMR_DNA-<taxgroup> FASTA files); card: the unpacked broadstreet directory (card.json);
pointfinder: the pointfinder_db directory (one directory per species).

Output (in --out): mutations.tsv (one row per entry and alternative), ref_pairs.tsv (reference
alignments), summary.md, info.json and counts.json (for the release manifest).
"""
import csv
import shutil
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.Seq import Seq

PROT_ACC = re.compile(r"^(?:[A-Z]{2}_\d+|[A-Z]{3}\d{5,7})\.\d+$")
# patterns of mutation symbols, tried in order (all on upper-case text except Var/del/dup/ins)
PATTERNS = [
    ("promoter_substitution", re.compile(r"^(?P<pos>-\d+)(?P<ref>[ACGTU])>(?P<alt>[ACGTU])$")),
    ("substitution", re.compile(r"^(?P<ref>[A-Z])(?P<pos>-?\d+)(?P<alt>[A-Z])$")),
    ("stop", re.compile(r"^(?P<ref>[A-Z])(?P<pos>-?\d+)(?:STOP|TER|\*)$", re.I)),
    ("start_loss", re.compile(r"^(?P<ref>M)(?P<pos>1)(?:VAR|\?)$", re.I)),
    ("any_substitution", re.compile(r"^(?P<ref>[A-Z])(?P<pos>\d+)VAR$", re.I)),
    ("promoter_any_substitution", re.compile(r"^(?P<pos>-\d+)(?P<ref>[ACGT])>VAR$", re.I)),
    ("deletion", re.compile(r"^(?P<ref>[A-Z])(?P<pos>\d+)_[A-Z]\d+DEL$", re.I)),
    ("duplication", re.compile(r"^(?P<ref>[A-Z])(?P<pos>\d+)(?:_[A-Z]\d+)?DUP$", re.I)),
    ("insertion", re.compile(r"^(?P<ref>[A-Z])(?P<pos>\d+)_[A-Z]\d+INS(?P<alt>[A-Z]+)$", re.I)),
    ("insertion", re.compile(r"^INS(?P<pos>-?\d+)(?P<alt>[A-Z]+)$")),          # PointFinder
    ("deletion", re.compile(r"^DEL(?P<pos>-?\d+)(?P<ref>[A-Z]+)$")),           # PointFinder
    ("deletion", re.compile(r"^(?P<ref>[A-Z]+)(?P<pos>-?\d+)_?DEL$", re.I)),
    ("frameshift", re.compile(r"^(?P<ref>[A-Z])(?P<pos>-?\d+)\w*FS", re.I)),
    ("insertion_or_delins", re.compile(r"^(?P<ref>[A-Z])(?P<pos>-?\d+)(?P<alt>[A-Z]{2,})$")),
    ("mnv_or_delins", re.compile(r"^(?P<ref>[A-Z]{2,})(?P<pos>-?\d+)(?P<alt>[A-Z]+)$")),
]
COLS = ["mut_id", "db", "taxon", "genus", "gene", "gene_key", "seq_type", "kind", "pos", "ref", "alt",
        "symbol", "ref_id", "ref_check", "extra",
        "numbering", "anchor", "lifted_pos", "lift_check", "issues",
        "species", "species_anchor", "species_lifted_pos", "species_lift_check"]


# (db, ref_id) -> list of candidate reference sequences (protein or nucleotide, as the entries)
REFSEQ = defaultdict(list)
# (db, ref_id) -> index of the first base of the gene in a reference that carries upstream sequence
# (PointFinder <gene>_promoter_size_<N>bp files: N bases of promoter, then the gene)
REFORIGIN = {}
# (db, ref_id) -> number of whole codons before the start codon of a protein-coding reference
# whose file begins with a 5' leader (e.g. PointFinder klebsiella/rpsL.fsa: 12 nt = 4 codons).
# PointFinder numbers codons from the first base of the file, so its entries may be meant in
# protein numbering (start codon = 1) while the tool tests file codons.
LEADER = {}
START_CODONS = ("ATG", "GTG", "TTG")
# gene-name synonyms for the comparison key (rrs/rrl: M. tuberculosis names in PointFinder;
# grlA/grlB: S. aureus names of parC/parE)
SYNONYMS = {"rrs": "16s", "rrl": "23s", "grla": "parc", "grlb": "pare", "ef-tu": "tufa", "tuf": "tufa"}


def warn(msg):
    print(f"[warning] {msg}", file=sys.stderr)


def genus_of(taxon):
    t = re.split(r"[\s_]+", str(taxon).strip())[0] if str(taxon).strip() else ""
    return t[:1].upper() + t[1:].lower() if t else "(unspecified)"


SPECIES_ALIASES_FILE = Path(__file__).with_name("species_aliases.yaml")


def load_species_aliases(path=SPECIES_ALIASES_FILE):
    import yaml
    d = yaml.safe_load(Path(path).read_text()) or {}
    pools = {sp: name for name, members in (d.get("pools") or {}).items() for sp in members}
    corr = dict(d.get("corrections") or {}, **(d.get("genus_labels_extra") or {}))
    return d.get("genus_labels") or {}, corr, pools, d.get("valid_species") or {}


def species_of(taxon, aliases, pooled):
    """'Genus species' of a database label; a genus-only label through the alias table (else
    the genus itself); with pooled, the pool name of pooled species."""
    genus_labels, corrections, pools, valid = aliases
    raw = " ".join(str(taxon).split())
    if raw in corrections:                 # collective labels ("Klebsiella mutant") and misspellings
        sp = corrections[raw]
        return pools.get(sp, sp) if pooled else sp
    w = [x for x in re.split(r"[\s_]+", str(taxon).strip()) if x]
    if not w:
        return "(unspecified)"
    g = w[0][:1].upper() + w[0][1:].lower()
    if len(w) < 2 or w[1].lower() in ("sp", "sp.", "spp", "spp."):
        sp = genus_labels.get(g, g)
    elif g in valid and w[1].lower() not in valid[g]:
        sp = f"{g} {valid[g][0]}"                       # serovar / collective name
    else:
        sp = f"{g} {w[1].lower()}"
    sp = corrections.get(sp, sp)
    return pools.get(sp, sp) if pooled else sp


def species_liftover(rows, aliases, pooled):
    """Liftover with the group key at species level, on copies of the rows; returns the copies
    (genus field = species key) and the pair statistics. The genus-level results in rows are
    untouched."""
    cp = [dict(r, genus=species_of(r["taxon"], aliases, pooled), issues="") for r in rows]
    pair_stats, _ = liftover(cp, {})
    return cp, pair_stats


def overlap(rows):
    """Database sets of the distinct lifted changes and positions (as in summary.md)."""
    full, site = defaultdict(set), defaultdict(set)
    for r in rows:
        if r["kind"] in ("substitution", "promoter_substitution", "combination_substitution") \
                and r["pos"] != "" and r["lifted_pos"] != "":
            full[(r["genus"], r["gene_key"], r["seq_type"], r["lifted_pos"], r["ref"], r["alt"])].add(r["db"])
            site[(r["genus"], r["gene_key"], r["seq_type"], r["lifted_pos"])].add(r["db"])
    return (Counter("+".join(sorted(v)) for v in full.values()),
            Counter("+".join(sorted(v)) for v in site.values()))


def gene_key(gene):
    """gyrA, gyrA_1, 23S_rrlB, 23S rRNA -> gyra, gyra, 23s, 23s (comparison key only)."""
    k = re.split(r"[\s_]+", gene.strip())[0].lower() if gene.strip() else ""
    return SYNONYMS.get(k, k)


def read_fasta(path):
    seqs, head, buf = [], None, []
    with open(path, errors="replace") as fh:
        for ln in fh:
            ln = ln.rstrip("\n")
            if ln.startswith(">"):
                if head is not None:
                    seqs.append((head, "".join(buf)))
                head, buf = ln[1:].strip(), []
            elif ln:
                buf.append(ln.strip())
    if head is not None:
        seqs.append((head, "".join(buf)))
    return seqs


def revcomp(nt):
    return nt.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def check_at(seq, idx, ref):
    if not seq:
        return "no_ref"
    if idx is None or idx < 0 or not ref:
        return "na"
    got = seq[idx:idx + len(ref)].upper()
    if len(got) < len(ref):
        return "out_of_range"
    return "ok" if got == ref.upper() else f"mismatch:{got}"


def longest_orfs(nt, minlen=50):
    """Translations of the longest ORF (ATG/GTG/TTG ... stop) on each strand; the start codon
    is read as M."""
    out = []
    for s in (nt, revcomp(nt)):
        best = ""
        for f in range(3):
            prot = str(Seq(s[f:len(s) - (len(s) - f) % 3]).translate()) if len(s) > f + 3 else ""
            i = 0
            for seg in prot.split("*"):
                cod_start = f + 3 * i
                for k, _ in enumerate(seg):
                    c = s[cod_start + 3 * k:cod_start + 3 * k + 3]
                    if c in ("ATG", "GTG", "TTG"):
                        if len(seg) - k > len(best):
                            best = "M" + seg[k + 1:]
                        break
                i += len(seg) + 1
        if len(best) >= minlen:
            out.append(best)
    return out


def cds_leader(nt, max_leader=60):
    """Codons before the start of the CDS in a nucleotide reference that does not begin with a
    start codon: the first in-frame start codon (within max_leader nt) from which the sequence
    reads without a stop to its last codon. 0 if the file begins with a start codon or no such
    start exists."""
    nt = nt.upper()
    if nt[:3] in START_CODONS:
        return 0
    for k in range(3, min(max_leader, len(nt) - 3) + 1, 3):
        if nt[k:k + 3] in START_CODONS and "*" not in translate(nt[k:])[:-1]:
            return k // 3
    return 0


def translate(nt):
    nt = re.sub(r"[^ACGTN]", "", nt.upper().replace("U", "T"))
    nt = nt[:len(nt) - len(nt) % 3]
    return str(Seq(nt).translate()) if nt else ""


def parse_symbol(sym, nucleotide=False):
    """Mutation part of a symbol (without the gene) -> (kind, pos, ref, alt)."""
    t = sym.strip()
    if nucleotide:
        t = t.upper().replace("U", "T") if not re.search(r"(?i)dup|ins|del|fs", t) else t
    for kind, rx in PATTERNS:
        m = rx.match(t)
        if not m:
            continue
        d = m.groupdict()
        pos, ref, alt = int(d["pos"]), (d.get("ref") or "").upper(), (d.get("alt") or "").upper()
        if kind == "substitution" and ref == alt:
            kind = "synonymous"
        elif kind == "insertion_or_delins":
            kind = "insertion" if alt.startswith(ref) else "delins"
        elif kind == "mnv_or_delins":
            kind = "mnv" if len(ref) == len(alt) else "delins"
        elif kind == "stop":
            alt = "*"
        elif kind.endswith("any_substitution"):
            alt = "any"
        elif kind in ("deletion", "duplication", "start_loss", "frameshift"):
            alt = alt or kind
        if pos < 0 and not kind.startswith("promoter_"):
            kind = f"promoter_{kind}"
        return kind, pos, ref, alt
    return "other", None, "", sym


def check_ref(seq, pos, ref):
    """'ok' / 'mismatch:<residue>' / 'out_of_range' / 'no_ref' / 'na'.
    Negative (promoter) positions are tried counted back from the end of the reference
    (-1 = last base): 'ok_end' / 'mismatch_end:<base>'."""
    if not seq:
        return "no_ref"
    if pos is not None and pos < 0 and ref and len(seq) + pos >= 0:
        got = seq[len(seq) + pos:len(seq) + pos + len(ref)].upper()
        return "ok_end" if got == ref.upper() else f"mismatch_end:{got}"
    if pos is None or not ref or pos < 1:
        return "na"
    got = seq[pos - 1:pos - 1 + len(ref)].upper()
    if len(got) < len(ref):
        return "out_of_range"
    return "ok" if got == ref.upper() else f"mismatch:{got}"


def row(**kw):
    r = {c: "" for c in COLS}
    r.update(kw)
    r["gene_key"] = gene_key(r["gene"])
    r["genus"] = genus_of(r["taxon"])
    return r


# ------------------------------------------------------------------ AMRFinderPlus
def tsv_rows(path):
    with open(path, newline="", errors="replace") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        rd.fieldnames = [f.lstrip("#").strip() for f in rd.fieldnames]
        header = list(rd.fieldnames)
        return header, list(rd)


def split_symbol(sym):
    """gyrA_S83L -> (gyrA, S83L); the gene name may itself contain '_' (16S_rrsB_A523C)."""
    gene, _, mut = sym.rpartition("_")
    return (gene, mut) if gene else ("", sym)


def probe_amrfinder(d, info):
    d = Path(d)
    out = []
    prot = next((d / n for n in ("AMRProt.fa", "AMRProt") if (d / n).exists()), None)
    by_acc, mut_refs, mut_heads = {}, defaultdict(list), []
    if prot:
        for head, s in read_fasta(prot):
            if "|mutation|" in head:
                # reference of a point-mutation gene: <acc>:<pos>:<symbol>|...|mutation|...
                acc = head.split("|", 1)[0].split(":", 1)[0]
                mut_refs[acc].append(s.upper())
                if len(mut_heads) < 3:
                    mut_heads.append(head[:150])
                continue
            for tok in re.split(r"[|\s]", head):
                if PROT_ACC.match(tok):
                    by_acc.setdefault(tok, s.upper())
    info["amrfinder.proteins with normal header"] = len(by_acc)
    info["amrfinder.'|mutation|' headers (accessions / sequences)"] = \
        [len(mut_refs), sum(len(v) for v in mut_refs.values())]
    info["amrfinder.'|mutation|' header sample"] = mut_heads
    info["amrfinder.distinct sequences per mutation accession"] = dict(Counter(
        len(set(v)) for v in mut_refs.values()))

    for acc in set(by_acc) | set(mut_refs):
        REFSEQ[("amrfinder", acc)] = ([by_acc[acc]] if acc in by_acc else []) + mut_refs.get(acc, [])

    def prot_check(acc, pos, ref, alt):
        cands = ([by_acc[acc]] if acc in by_acc else []) + mut_refs.get(acc, [])
        if not cands:
            return "no_ref"
        res = [check_ref(c, pos, ref) for c in cands]
        if "ok" in res:
            return "ok" if all(x == "ok" for x in res) else "ok_some"
        if alt and alt.isalpha() and any(check_ref(c, pos, alt) == "ok" for c in cands):
            return "alt_in_ref"
        return res[0]
    mf = next((d / n for n in ("AMRProt-mutation.tsv", "AMRProt-mutation.tab") if (d / n).exists()), None)
    if mf:
        header, rows = tsv_rows(mf)
        info["amrfinder.AMRProt-mutation header"] = header
        info["amrfinder.AMRProt-mutation sample"] = rows[:3]
        acc_col = next((c for c in header if c.startswith("accession")), None)
        pos_col = next((c for c in header if "position" in c), None)
        for r in rows:
            sym = r.get("standard_mutation_symbol", "")
            gene, mut = split_symbol(sym)
            kind, pos, ref, alt = parse_symbol(mut)
            extra = []
            # the mutation_position column is the position on the reference protein; the symbol
            # may use another numbering (e.g. E. coli: Enterococcus gyrA_S83I at position 84)
            if pos_col and pos is not None and r.get(pos_col, "").lstrip("-").isdigit() \
                    and int(r[pos_col]) != pos:
                extra.append(f"symbol position {pos}")
                pos = int(r[pos_col])
            acc = r.get(acc_col, "") if acc_col else ""
            rep = r.get("reported_mutation_symbol", "")
            if rep and rep != sym:
                extra.append(f"reported {rep}")
            out.append(row(db="amrfinder", taxon=r.get("taxgroup", ""), gene=gene, seq_type="protein",
                           kind=kind, pos="" if pos is None else pos, ref=ref, alt=alt, symbol=sym,
                           ref_id=acc, ref_check=prot_check(acc, pos, ref, alt),
                           extra="; ".join(extra)))
    else:
        warn("AMRFinderPlus: AMRProt-mutation.tsv not found")
    for tf in sorted(d.glob("AMR_DNA-*.tsv")) + sorted(d.glob("AMR_DNA-*.tab")):
        tax = tf.stem.split("-", 1)[1]
        fa = next((p for p in (d / tf.stem, d / f"{tf.stem}.fa", d / f"{tf.stem}.fasta") if p.exists()), None)
        dna = {}
        if fa:
            for head, s in read_fasta(fa):
                dna[head.split()[0]] = s.upper()
        else:
            info.setdefault("amrfinder.DNA FASTA missing", []).append(tf.stem)
        header, rows = tsv_rows(tf)
        info.setdefault("amrfinder.AMR_DNA header", header)
        id_col = header[0]
        for r in rows:
            sym = r.get("standard_mutation_symbol") or r.get("mutation_symbol") or ""
            gene, mut = split_symbol(sym)
            kind, pos, ref, alt = parse_symbol(mut, nucleotide=True)
            pc = (r.get("mutation_position") or "").strip()
            dna_extra = ""
            if pos is not None and re.fullmatch(r"-?\d+", pc) and int(pc) != pos:
                if pos < 0 and int(pc) > 0:
                    # promoter: keep the position relative to the gene start (as PointFinder and
                    # CARD give it); the column locates the gene start in the stored region
                    REFORIGIN[("amrfinder", r.get(id_col, ""))] = int(pc) - 1 - pos
                    dna_extra = f"region position {pc}"
                else:
                    dna_extra = f"symbol position {pos}"
                    pos = int(pc)
            rid = r.get(id_col, "")
            seq = dna.get(rid, "") or dna.get(rid.split(":")[0], "")
            if seq:
                REFSEQ[("amrfinder", rid)] = [seq]
            out.append(row(db="amrfinder", taxon=tax, gene=gene, seq_type="nucleotide", kind=kind,
                           pos="" if pos is None else pos, ref=ref, alt=alt, symbol=sym, ref_id=rid,
                           ref_check=(check_at(seq, REFORIGIN[("amrfinder", rid)] + pos, ref)
                                      if pos is not None and pos < 0 and ("amrfinder", rid) in REFORIGIN
                                      else check_ref(seq, pos, ref)),
                           extra=dna_extra))
    # gene positions on promoter-region references: back to gene-relative numbering
    for r in out:
        k = ("amrfinder", r["ref_id"])
        if k in REFORIGIN and r["extra"].startswith("symbol position "):
            sp = int(r["extra"].split()[-1])
            if sp > 0:
                seq = (REFSEQ.get(k) or [""])[0]
                r["pos"], r["extra"] = sp, f"region position {r['pos']}"
                r["ref_check"] = check_at(seq, REFORIGIN[k] + sp - 1, r["ref"])
    return out


# ------------------------------------------------------------------ CARD
SKIP_TOKENS = {"subsp.", "str.", "strain", "substr.", "serovar", "pv."}


def card_taxon_gene(model_name):
    """'Escherichia coli gyrA conferring resistance to fluoroquinolones' -> ('Escherichia coli', 'gyrA');
    'Staphylococcus aureus subsp. aureus ... mprF ...' skips the subspecies part;
    'Escherichia coli 16S rRNA mutation ...' -> ('Escherichia coli', '16S')."""
    toks = model_name.split()
    if len(toks) < 3 or not toks[0][:1].isupper():
        return "", toks[0] if toks else model_name
    taxon, i = " ".join(toks[:2]), 2
    while i < len(toks) - 1 and toks[i].lower() in SKIP_TOKENS:
        i += 2
    return taxon, toks[i] if i < len(toks) else ""


def probe_card(d, info):
    cj = Path(d) / "card.json"
    with open(cj) as fh:
        card = json.load(fh)
    info["card.version"] = card.get("_version", "?")
    out, param_types, mtypes, tax_diff = [], Counter(), Counter(), Counter()
    for key, m in card.items():
        if key.startswith("_") or not isinstance(m, dict):
            continue
        mtype = m.get("model_type") or ""
        if "variant" not in mtype:
            continue
        mtypes[mtype] += 1
        seqtype = "nucleotide" if "rRNA" in mtype else "protein"
        seqs = list(((m.get("model_sequences") or {}).get("sequence") or {}).values())
        params = {pk: pv for pk, pv in (m.get("model_param") or {}).items()
                  if isinstance(pv, dict) and isinstance(pv.get("param_value"), dict)}
        # param_value keys are referenced by co-dependent parameters (e.g. 'G247S+40052')
        by_key = {str(k): str(v) for pv in params.values() for k, v in pv["param_value"].items()}
        model_taxon, gene = card_taxon_gene(m.get("model_name", ""))
        for pk, pv in params.items():
            ptype = pv.get("param_type") or pk
            param_types[ptype] += 1
        for sq in seqs or [{}]:
            seq_taxon = (sq.get("NCBI_taxonomy") or {}).get("NCBI_taxonomy_name", "")
            if model_taxon and genus_of(seq_taxon) != genus_of(model_taxon):
                tax_diff[f"{model_taxon} <- {seq_taxon}"] += 1
            ref_seq = ((sq.get("protein_sequence") or {}).get("sequence", "") if seqtype == "protein"
                       else (sq.get("dna_sequence") or {}).get("sequence", "")).upper()
            # CARD stores the genomic plus strand; 'strand: -' genes are to be reverse complemented
            if seqtype == "nucleotide" and (sq.get("dna_sequence") or {}).get("strand") == "-":
                ref_seq = revcomp(ref_seq)
            if ref_seq and ref_seq not in REFSEQ[("card", f"ARO:{m.get('ARO_accession', '')}")]:
                REFSEQ[("card", f"ARO:{m.get('ARO_accession', '')}")].append(ref_seq)
            for pk, pv in params.items():
                ptype = pv.get("param_type") or pk
                if "bit-score" in ptype.lower() or "bit_score" in pk:
                    continue
                for val in pv["param_value"].values():
                    toks = [x.strip() for x in re.split(r"[,+]", str(val)) if x.strip()]
                    toks = [by_key.get(x, x) if x.isdigit() else x for x in toks]
                    parts = [y.strip() for x in toks for y in re.split(r"[,+]", x) if y.strip()]
                    for p in parts:
                        kind, pos, ref, alt = parse_symbol(p, nucleotide=seqtype == "nucleotide"
                                                          or bool(re.match(r"^-?\d+[acgt]>", p)))
                        if len(parts) > 1:
                            kind = f"combination_{kind}"
                        # promoter entries of a protein model: the model has no nucleotide
                        # reference for them (a separate, sequence-less reference id)
                        prom_of_prot = "promoter" in kind and seqtype == "protein"
                        out.append(row(db="card", taxon=model_taxon or seq_taxon, gene=gene,
                                       seq_type="nucleotide" if prom_of_prot else seqtype, kind=kind,
                                       pos="" if pos is None else pos, ref=ref, alt=alt, symbol=p,
                                       ref_id=f"ARO:{m.get('ARO_accession', '')}"
                                              + ("#promoter" if prom_of_prot else ""),
                                       ref_check="no_ref" if prom_of_prot else check_ref(ref_seq, pos, ref),
                                       extra=f"param={ptype}; model={m.get('model_name', '')}; "
                                             f"ref_taxon={seq_taxon}"
                                             + (f"; combination={val}" if len(parts) > 1 else "")))
    info["card.variant model types"] = dict(mtypes)
    info["card.parameter types (variant models)"] = dict(param_types)
    info["card.models whose reference sequence is from another genus"] = dict(tax_diff.most_common(20))
    return out


# ------------------------------------------------------------------ PointFinder
def probe_pointfinder(d, info):
    d = Path(d)
    out, headers, unmatched, files, wrong_files = [], Counter(), defaultdict(set), {}, []
    for sp in sorted(p for p in d.iterdir() if p.is_dir() and not p.name.startswith(".")):
        ov = sp / "resistens-overview.txt"
        if not ov.exists():
            continue
        rna = set()
        if (sp / "RNA_genes.txt").exists():
            rna = {ln.strip().replace("-", "_") for ln in (sp / "RNA_genes.txt").read_text().splitlines()
                   if ln.strip() and not ln.startswith("#")}
        refs, by_head = {}, {}
        for f in sorted(sp.glob("*.fsa")):
            recs = read_fasta(f)
            if len(recs) == 1:      # per-gene file: the file name is the gene id
                gene_f = re.split(r"[-_]", f.stem)[0].lower()
                gene_h = re.split(r"[-_\s]", recs[0][0])[0].lower()
                if gene_f == sp.name.split("_")[0].lower():
                    pass        # species file (e.g. helicobacter_pylori.fsa): by header only
                elif gene_f != gene_h:
                    # the file holds another gene's sequence (e.g. ethA-promoter-size-74bp.fsa
                    # with an embA-promoter record): not used under its file name
                    wrong_files.append(f"{sp.name}/{f.name}: header '{recs[0][0][:50]}'")
                else:
                    refs.setdefault(f.stem, recs[0][1].upper())
                    refs.setdefault(f.stem.replace("-", "_"), recs[0][1].upper())
            for head, s in recs:    # combined files (e.g. <species>.fsa): by header, fallback only
                by_head.setdefault(head.split()[0], s.upper())
        for k, v in by_head.items():
            refs.setdefault(k, v)
        files[sp.name] = sorted(p.name for p in sp.iterdir() if p.is_file())
        header = None
        for ln in ov.read_text(errors="replace").splitlines():
            if not ln.strip():
                continue
            if ln.startswith("#"):
                if header is None and "gene_id" in ln.lower():
                    header = [h.strip().lstrip("#").lower() for h in ln.split("\t")]
                    headers["\t".join(header)] += 1
                continue
            if header is None:
                continue
            f = ln.split("\t")
            r = dict(zip(header, f + [""] * (len(header) - len(f))))
            gid = r.get("gene_id", "").strip()
            is_rna = (gid.replace("-", "_") in rna or gene_key(gid) in {gene_key(x) for x in rna}
                      or gene_key(gid) in ("16s", "23s"))
            pos_s = r.get("codon_pos", "").strip()
            pos = int(pos_s) if re.fullmatch(r"-?\d+", pos_s) else None
            ref = r.get("ref_codon", "").strip().upper()
            seqtype = "nucleotide" if is_rna or (pos is not None and pos < 0) else "protein"
            nt = refs.get(gid, "")
            if not nt:
                unmatched[sp.name].add(gid)
            mpr = re.search(r"_promoter_size_(\d+)bp$", gid)
            origin = int(mpr.group(1)) if mpr else 0
            ref_id = f"{sp.name}/{gid}"
            if seqtype == "nucleotide":
                seq = nt
                if origin:
                    REFORIGIN[("pointfinder", ref_id)] = origin
                idx = None if pos is None else (origin + pos if pos < 0 and origin
                                                else (pos - 1 + origin if pos > 0 else None))
            else:
                # protein positions of a promoter file count from the gene start (after N bases)
                if origin:
                    ref_id += "#cds"
                seq = translate(nt[origin:])
                idx = pos - 1 if pos and pos > 0 else None
                lead = 0 if origin else cds_leader(nt)
                if lead:
                    LEADER[("pointfinder", ref_id)] = lead
            if seq:
                REFSEQ[("pointfinder", ref_id)] = [seq]
                if origin:      # the gene may be stored on the other strand / elsewhere in the file
                    REFSEQ[("pointfinder", ref_id)].append(translate(revcomp(nt)[origin:]))
                    for o in longest_orfs(nt):
                        if o not in REFSEQ[("pointfinder", ref_id)]:
                            REFSEQ[("pointfinder", ref_id)].append(o)
            # for protein entries: the codon at the stated position vs Ref_nuc (frame/offset check)
            codon = (nt[origin + (pos - 1) * 3:origin + pos * 3]
                     if nt and pos and pos > 0 and seqtype == "protein" else "")
            alts = [x.strip() for x in r.get("res_codon", "").split(",") if x.strip()]
            for alt in alts or [""]:
                if len(ref) == 1 and len(alt) == 1:
                    kind = "stop" if alt == "*" else "substitution"
                elif len(ref) == 1 and alt == ref:
                    kind = "synonymous"
                elif "del" in alt.lower() or "del" in ref.lower():
                    kind = "deletion"
                elif "ins" in alt.lower() or "ins" in ref.lower():
                    kind = "insertion"
                else:
                    kind = "other"
                if pos is not None and pos < 0:
                    kind = f"promoter_{kind}"
                if r.get("required_mut", "").strip():
                    kind = f"combination_{kind}"
                out.append(row(db="pointfinder", taxon=sp.name, gene=gid, seq_type=seqtype, kind=kind,
                               pos="" if pos is None else pos, ref=ref, alt=alt,
                               symbol=f"{gid}_{ref}{pos_s}{alt}", ref_id=ref_id,
                               ref_check=((check_at(seq, idx, ref) if (origin and seqtype == "nucleotide")
                                           else check_ref(seq, pos, ref)) if len(ref) == 1 else "na"),
                               extra="; ".join(x for x in (
                                   f"required={r['required_mut']}" if r.get("required_mut", "").strip() else "",
                                   f"ref_nuc={r.get('ref_nuc', '')}",
                                   f"codon_at_pos={codon}" if codon else "") if x)))
    info["pointfinder.headers"] = dict(headers)
    info["pointfinder.files whose record names another gene (not used)"] = wrong_files
    info["pointfinder.gene ids without reference FASTA"] = {k: sorted(v) for k, v in unmatched.items()}
    info["pointfinder.files of species with unmatched ids"] = {k: files[k] for k in unmatched}
    return out


# ------------------------------------------------------------------ liftover
DB_PRIORITY = ("amrfinder", "pointfinder", "card")
SUBST_LIKE = ("substitution", "stop", "any_substitution", "synonymous")
_ALIGNERS = {}


def make_aligner(seq_type):
    if seq_type in _ALIGNERS:
        return _ALIGNERS[seq_type]
    al = PairwiseAligner()
    al.mode = "global"
    if seq_type == "protein":
        al.substitution_matrix = substitution_matrices.load("BLOSUM62")
        al.open_gap_score, al.extend_gap_score = -11, -1
    else:
        al.match_score, al.mismatch_score = 2, -3
        al.open_gap_score, al.extend_gap_score = -5, -2
    # free end gaps: a reference may be partial or carry flanking sequence
    for new, old in (("end_insertion_score", "target_end_gap_score"),
                     ("end_deletion_score", "query_end_gap_score")):
        try:
            setattr(al, new, 0)
        except (AttributeError, ValueError):
            setattr(al, old, 0)
    _ALIGNERS[seq_type] = al
    return al


_MAPS = {}


def align_map(aseq, oseq, seq_type):
    """Map own index -> anchor index (dict), identity %, coverage, strand. Nucleotides: both
    strands are tried. Results are cached by sequence pair."""
    key = (aseq, oseq, seq_type)
    if key in _MAPS:
        return _MAPS[key]
    al = make_aligner(seq_type)
    best = None
    for strand, q in (("+", oseq), ("-", revcomp(oseq))) if seq_type == "nucleotide" else (("+", oseq),):
        try:
            aln = al.align(aseq, q)[0]
        except Exception as e:     # e.g. characters outside the matrix
            warn(f"alignment failed: {e}")
            continue
        if best is None or aln.score > best[0].score:
            best = (aln, strand, q)
    if best is None:
        _MAPS[key] = None
        return None
    aln, strand, q = best
    m, same, cols = {}, 0, 0
    n = len(oseq)
    for (a0, a1), (o0, o1) in zip(*aln.aligned):
        a0, a1, o0 = int(a0), int(a1), int(o0)
        for k in range(a1 - a0):
            own = o0 + k if strand == "+" else n - 1 - (o0 + k)
            m[own] = a0 + k
            cols += 1
            same += aseq[a0 + k] == q[o0 + k]
    res = (m, round(100 * same / cols, 1) if cols else 0.0, round(cols / n, 2) if n else 0.0, strand)
    _MAPS[key] = res
    return res


def base_index(pos, ref_check, seq, origin=0):
    """0-based index on the own reference in its own numbering, or None."""
    if pos == "" or pos is None:
        return None
    pos = int(pos)
    if pos > 0:
        return origin + pos - 1
    if origin:
        return origin + pos
    if ref_check.startswith("ok_end") or ref_check.startswith("mismatch_end"):
        return len(seq) + pos
    return None


def choose_refs(rows):
    """One reference sequence per (db, ref_id): the candidate (both strands for nucleotides) on
    which most entries check out."""
    by_ref = defaultdict(list)
    for r in rows:
        by_ref[(r["db"], r["ref_id"])].append(r)
    chosen = {}
    for key, rr in by_ref.items():
        cands = list(REFSEQ.get(key) or [])
        if not cands:
            continue
        origin = REFORIGIN.get(key, 0)
        sites = {(int(r["pos"]), r["ref"]) for r in rr if r["pos"] != "" and r["ref"].isalpha()}

        def score(c):
            return sum(check_at(c, base_index(p, "ok_end", c, origin), ref) == "ok" for p, ref in sites)
        best = max(cands, key=score)               # ties: the first (as stored)
        # the other strand only on clear evidence: with 1-2 sites, 4 bases match by chance too often
        if rr[0]["seq_type"] == "nucleotide" and not origin and len(sites) >= 3:
            rc = max((revcomp(c) for c in cands), key=score)
            if score(rc) >= 0.8 * len(sites) and score(best) < 0.5 * len(sites):
                best = rc
        chosen[key] = best
    return chosen, by_ref


def resolve_numbering(key, rows, seq, ecoli_seq, seq_type):
    """Which numbering do the entries of one reference use? Tested on distinct (position, ref)
    sites. Candidates: the own sequence ('own'), the own sequence shifted by k ('offset:+k',
    only with >= 3 distinct positions), the start codon of a reference with a 5' leader
    ('cds_leader:+k', k codons), the E. coli homologue ('ecoli', positions mapped through an
    alignment). Tied candidates that place every site on the same base count as one (the first
    in this order: leader, ecoli, offsets); tied candidates that disagree are listed in the label
    ('ambiguous:a|b'): their entries are not lifted over. If own and E. coli fit equally well and they differ at the tested positions,
    the label is 'own|ecoli' (ambiguous; own is used). Returns
    (label, function pos -> own index, n sites, n ok with own, n ok with the chosen)."""
    origin = REFORIGIN.get(key, 0)
    sites = sorted({(int(r["pos"]), r["ref"]) for r in rows
                    if r["pos"] != "" and int(r["pos"]) > 0 and r["ref"].isalpha()
                    and r["kind"].replace("combination_", "") in SUBST_LIKE})

    def own(p):
        return origin + p - 1

    def score(f):
        return sum(check_at(seq, f(p), ref) == "ok" for p, ref in sites)
    n, s_own = len(sites), score(own)
    if not n:
        return "own", own, 0, 0, 0
    emap = None
    if ecoli_seq and ecoli_seq != seq:
        res = align_map(seq, ecoli_seq, seq_type)      # E. coli index -> own index
        if res and res[2] >= 0.5:
            emap = res[0]

    def eco(p, em=emap):
        return em.get(p - 1) if em else None
    s_eco = score(eco) if emap else -1
    differs = emap and any(eco(p) != own(p) for p, _ in sites)
    if s_own >= 0.9 * n:
        if differs and s_eco == s_own:
            return "own|ecoli", own, n, s_own, s_own
        return "own", own, n, s_own, s_own
    cands = []
    # a 5' leader before the start codon: structural evidence, so tried whatever the number of
    # sites (unlike a free offset, which needs >= 3 distinct positions)
    lead = LEADER.get(key, 0)
    if lead:
        cands.append((f"cds_leader:+{lead}", (lambda kk: (lambda p: origin + p - 1 + kk))(lead)))
    if emap:
        cands.append(("ecoli", eco))
    if len({p for p, _ in sites}) >= 3:
        for k in range(-40, 41):
            if k:
                cands.append((f"offset:{k:+d}", (lambda kk: (lambda p: origin + p - 1 + kk))(k)))
    if cands:
        sb = max(score(f) for _, f in cands)
        if sb > s_own and sb >= 0.8 * n:
            # ties: candidates that put every site on the same base are one answer (the first in
            # the order above: leader, ecoli, offsets); if they disagree, the label lists them
            tied = [(lab, f) for lab, f in cands if score(f) == sb]
            places = {}
            for lab, f in tied:
                places.setdefault(tuple(f(p) for p, _ in sorted(sites)), []).append(lab)
            first_lab, first_f = tied[0]
            if len(places) > 1:
                first_lab = "ambiguous:" + "|".join(labs[0] for labs in places.values())
            return first_lab, first_f, n, s_own, sb
    return ("unresolved" if s_own < 0.5 * n else "own"), own, n, s_own, s_own


def liftover(rows, info):
    """1. Numbering per reference (own / offset / E. coli). 2. Per (genus, gene key, sequence
    type) group: one anchor reference (priority amrfinder > pointfinder > card, the one with most
    entries); every other reference is aligned to it and the positions are carried over.
    lifted_pos is on the anchor (negative = upstream of its gene start)."""
    chosen, by_ref = choose_refs(rows)
    for r in rows:
        r["lift_check"] = "no_ref" if (r["db"], r["ref_id"]) not in chosen else "not_lifted"
    groups = defaultdict(set)
    for r in rows:
        groups[(r["genus"], r["gene_key"], r["seq_type"])].add((r["db"], r["ref_id"]))

    def pick(refs):
        refs = [x for x in refs if x in chosen]
        return min(refs, key=lambda x: (DB_PRIORITY.index(x[0]), -len(by_ref[x]), x[1])) if refs else None
    ecoli = {(gk, st): pick(refs) for (g, gk, st), refs in groups.items()
             if g in ("Escherichia", "Escherichia coli")}
    # rRNA references stored on the other strand than the E. coli rRNA: turned around (with
    # one or two sites the own check cannot tell the strand; see choose_refs)
    # rRNA strand: the own check cannot tell it with 1-2 sites (4 bases), and with the strict
    # nucleotide scoring a distant rRNA can align better to the reverse complement (stems).
    # Evidence, in this order: the universal 16S 515F motif; >= 3 own sites; a tolerant
    # alignment to the E. coli rRNA with a clear margin.
    flipped, strand_ev = [], []
    tol = PairwiseAligner()
    tol.mode = "global"
    tol.match_score, tol.mismatch_score, tol.open_gap_score, tol.extend_gap_score = 1, -1, -2, -1
    for new, old in (("end_insertion_score", "target_end_gap_score"),
                     ("end_deletion_score", "query_end_gap_score")):
        try:
            setattr(tol, new, 0)
        except (AttributeError, ValueError):
            setattr(tol, old, 0)
    motif16 = re.compile(r"GTG[CT]CAGC[AC]GCCGCGGTAA")
    for key, rr in sorted(by_ref.items()):
        gk, st = rr[0]["gene_key"], rr[0]["seq_type"]
        e = ecoli.get((gk, st))
        if key not in chosen or st != "nucleotide" or gk not in ("16s", "23s") or REFORIGIN.get(key):
            continue
        fwd = chosen[key]
        rc = revcomp(fwd)
        sites = {(int(r["pos"]), r["ref"]) for r in rr if r["pos"] != "" and int(r["pos"]) > 0
                 and r["ref"].isalpha()}
        ok_f = sum(check_at(fwd, p - 1, x) == "ok" for p, x in sites)
        ok_r = sum(check_at(rc, p - 1, x) == "ok" for p, x in sites)
        m_f, m_r = (bool(motif16.search(fwd)), bool(motif16.search(rc))) if gk == "16s" else (None, None)
        s_f = s_r = None
        if e and e != key:
            s_f, s_r = tol.score(chosen[e], fwd), tol.score(chosen[e], rc)
        # the strand is decided from the sequence alone (16S motif, alignment to E. coli rRNA);
        # the entries' own sites are reported (ok_stored/ok_reversed) but not used: they are
        # what is being tested, and on a wrongly stored record they fit the wrong strand
        if m_f is not None and m_f != m_r:
            turn, why = m_r, "16S motif"
        elif s_f is not None and s_r > 0 and s_r > 1.2 * max(s_f, 1):
            turn, why = True, "alignment to E. coli"
        else:
            turn, why = False, "no evidence against the stored strand"
        strand_ev.append(dict(ref=f"{key[0]}:{key[1]}", genus=rr[0]["genus"], gene=gk, sites=len(sites),
                              ok_stored=ok_f, ok_reversed=ok_r, motif_stored=m_f, motif_reversed=m_r,
                              score_stored=s_f, score_reversed=s_r, turned=turn, evidence=why))
        if turn:
            chosen[key] = rc
            flipped.append(f"{key[0]}:{key[1]}")
            # the tool reads the other strand: the stored sequence (AMRFinderPlus, PointFinder) or
            # the sequence turned by the model's strand label (CARD)
            what = ("strand_label_contradicts_sequence" if key[0] == "card"
                    else "stored_reverse_complement")
            for r in rr:
                add_issue(r, f"{what} ({why})")
    info["liftover.rRNA references turned around"] = flipped
    info["_strand_evidence"] = strand_ev
    numbering, num_stats = {}, []
    for key, rr in by_ref.items():
        if key not in chosen:
            continue
        gk, st = rr[0]["gene_key"], rr[0]["seq_type"]
        e = ecoli.get((gk, st))
        lab, f, n, s_own, s_best = resolve_numbering(key, rr, chosen[key], chosen[e] if e else "", st)
        numbering[key] = (lab, f)
        if lab != "own":
            num_stats.append(dict(db=key[0], ref=key[1], genus=rr[0]["genus"], gene=rr[0]["gene"],
                                  numbering=lab, testable=n, ok_own=s_own, ok_chosen=s_best))
    for r in rows:
        k = (r["db"], r["ref_id"])
        r["numbering"] = numbering[k][0] if k in numbering else ""

    def own_index(r):
        k = (r["db"], r["ref_id"])
        if r["pos"] == "":
            return None
        p = int(r["pos"])
        if p > 0 and k in numbering:
            return numbering[k][1](p)
        return base_index(p, r["ref_check"], chosen[k], REFORIGIN.get(k, 0))

    pair_stats, n_aln = [], 0
    for (genus, gk, st), refs in sorted(groups.items()):
        anchor = pick(refs)
        if anchor is None:
            continue
        refs = sorted(x for x in refs if x in chosen)     # sets: hash order varies between runs
        aseq, aorig = chosen[anchor], REFORIGIN.get(anchor, 0)
        maps = {anchor: None}
        for ref in refs:
            if ref == anchor:
                continue
            res = align_map(aseq, chosen[ref], st)
            if res is None:
                continue
            n_aln += 1
            m, ident, cov, strand = res
            maps[ref] = m
            offs = Counter()
            for r in by_ref[ref]:
                if (r["genus"], r["gene_key"], r["seq_type"]) != (genus, gk, st):
                    continue
                i = own_index(r)
                if i is not None and i in m:
                    offs[m[i] - i] += 1
            pair_stats.append(dict(genus=genus, gene=gk, seq_type=st, anchor=f"{anchor[0]}:{anchor[1]}",
                                   ref=f"{ref[0]}:{ref[1]}", len_anchor=len(aseq), len_ref=len(chosen[ref]),
                                   identity=ident, coverage=cov, strand=strand,
                                   numbering=numbering.get(ref, ("",))[0],
                                   offsets=dict(offs.most_common(3))))
        a_prom_ok = bool(aorig) or any(r["pos"] != "" and int(r["pos"]) < 0 and r["ref_check"].startswith("ok")
                                       for r in by_ref[anchor])
        # the anchor's own numbering (it may itself be offset or E. coli numbered)
        a_num = numbering.get(anchor, ("own", lambda p, o=aorig: o + p - 1))[1]

        def gsites(ref):
            return {(int(r["pos"]), r["ref"]) for r in by_ref[ref]
                    if (r["genus"], r["gene_key"], r["seq_type"]) == (genus, gk, st)
                    and r["pos"] != "" and int(r["pos"]) > 0 and r["ref"].isalpha()
                    and r["kind"].replace("combination_", "") in SUBST_LIKE}

        def gsymbols(ref):
            return {(r["pos"], r["ref"], r["alt"]) for r in by_ref[ref]
                    if (r["genus"], r["gene_key"], r["seq_type"]) == (genus, gk, st)}
        a_symbols = gsymbols(anchor)
        for ref in refs:
            if ref == anchor:
                continue
            sites = gsites(ref)
            ok = sum(check_at(aseq, a_num(p), x) == "ok" for p, x in sites)
            fits = bool(sites) and ok >= 0.8 * len(sites)
            # (a) the same database lists the same mutations on several references (e.g. one
            #     list for C. jejuni and C. coli 23S): one shared numbering, the anchor's -
            #     even if the positions also happen to fit the own sequence (4 bases: chance)
            shared = ref[0] == anchor[0] and gsymbols(ref) and gsymbols(ref) <= a_symbols
            # (b) entries fitting neither their own sequence nor E. coli
            unresolved = numbering.get(ref, ("",))[0] == "unresolved"
            if fits and (shared or unresolved):
                label = "shared_with_anchor" if shared else "anchor"
                maps[ref] = "anchor"
                hit = False
                for x in num_stats:
                    if (x["db"], x["ref"]) == ref:
                        x["numbering"], x["ok_chosen"], hit = label, ok, True
                if not hit:
                    num_stats.append(dict(db=ref[0], ref=ref[1], genus=genus, gene=gk, numbering=label,
                                          testable=len(sites), ok_own=None, ok_chosen=ok))
                for r in by_ref[ref]:
                    if (r["genus"], r["gene_key"], r["seq_type"]) == (genus, gk, st):
                        r["numbering"] = label
                for p_ in pair_stats:
                    if p_["ref"] == f"{ref[0]}:{ref[1]}" and p_["anchor"] == f"{anchor[0]}:{anchor[1]}":
                        p_["numbering"] = label
        for ref in refs:
            if ref not in maps:
                continue
            m = maps[ref]
            if m == "anchor":
                for r in by_ref[ref]:
                    if (r["genus"], r["gene_key"], r["seq_type"]) != (genus, gk, st) or r["pos"] == "":
                        continue
                    r["anchor"] = f"{anchor[0]}:{anchor[1]}"
                    p = int(r["pos"])
                    j = a_num(p) if p > 0 else None
                    if j is None:
                        r["lifted_pos"], r["lift_check"] = p, "nominal"
                        continue
                    r["lifted_pos"] = j + 1 - aorig if j >= aorig else j - aorig
                    got = aseq[j:j + len(r["ref"])] if r["ref"].isalpha() else ""
                    r["lift_check"] = ("same_ref" if got == r["ref"] else f"anchor_has:{got}") \
                        if r["ref"].isalpha() else "na"
                continue
            for r in by_ref[ref]:
                if (r["genus"], r["gene_key"], r["seq_type"]) != (genus, gk, st):
                    continue
                r["anchor"] = f"{anchor[0]}:{anchor[1]}"
                # promoter positions whose convention could not be verified on the own
                # reference: compared as given (relative to the gene start)
                if r["pos"] != "" and int(r["pos"]) < 0 and not r["ref_check"].startswith("ok"):
                    r["lifted_pos"], r["lift_check"] = int(r["pos"]), "nominal"
                    continue
                i = own_index(r)
                if i is None:
                    r["lift_check"] = "not_lifted"
                    continue
                j = i if m is None else m.get(i)
                if j is None:
                    r["lift_check"] = "gap_in_anchor"
                    continue
                if int(r["pos"]) > 0:
                    r["lifted_pos"] = j + 1 - aorig if j >= aorig else j - aorig
                else:
                    r["lifted_pos"] = j - (aorig or len(aseq))
                    if not a_prom_ok:       # the anchor's promoter convention is not verified
                        r["lifted_pos"], r["lift_check"] = int(r["pos"]), "nominal"
                        continue
                got = aseq[j:j + len(r["ref"])] if r["ref"].isalpha() else ""
                r["lift_check"] = ("same_ref" if got == r["ref"] else f"anchor_has:{got}") \
                    if r["ref"].isalpha() else "na"
    # promoter entries without a nucleotide reference (CARD promoter entries of protein models):
    # positions relative to the gene start, compared as given
    for r in rows:
        if r["lift_check"] == "no_ref" and r["pos"] != "":
            r["lifted_pos"], r["lift_check"] = int(r["pos"]), "nominal"
    # references whose numbering is ambiguous (tied candidates on different bases): not lifted
    for r in rows:
        if r["numbering"].startswith("ambiguous:") and r["pos"] != "" and int(r["pos"]) > 0:
            r["lifted_pos"], r["lift_check"] = "", "ambiguous_numbering"
    info["liftover.entries with ambiguous numbering (not lifted)"] = sum(
        r["lift_check"] == "ambiguous_numbering" for r in rows)
    flag_ecoli_duplicates(by_ref, chosen, numbering, ecoli, info)
    info["liftover.alignments"] = n_aln
    return pair_stats, num_stats


def add_issue(r, text):
    r["issues"] = f"{r['issues']}; {text}" if r["issues"] else text


def flag_ecoli_duplicates(by_ref, chosen, numbering, ecoli, info, min_offset=5, near=2):
    """Entries that look like a duplicate of another entry of the same reference, written with
    the E. coli number instead of the own one (AMRFinderPlus S. aureus 23S: T2501A beside
    T2528A = E. coli T2500A). Entry x is flagged if another entry y of the same reference has
    the same reference and alternative base, y's own position differs from its E. coli
    position by at least min_offset, and x's position is within `near` of y's E. coli position.
    A single matching base is no evidence of the right position (4 letters), so such entries
    pass the own-reference check; the pattern of the other entries is the evidence.
    Where no entry with the same change is found but another entry's E. coli number is exactly
    the position of x, the entry is flagged as possible_ecoli_numbered_entry_at_site_of: it is
    E. coli-numbered too, but its change is not listed at the native position.
    Flagged (issues column) on nucleotide references only. On proteins a wrong entry passes the
    own check by chance far less often (20 letters), and neighbouring real mutations of the same
    residue type are common (e.g. M. tuberculosis GyrA D89N and D94N), so protein matches are
    only listed for manual review (info, summary)."""
    found, review = [], []
    for key, rr in sorted(by_ref.items()):
        if key not in chosen or key not in numbering or rr[0]["genus"].split(" ")[0] == "Escherichia":
            continue
        e = ecoli.get((rr[0]["gene_key"], rr[0]["seq_type"]))
        if not e or e == key:
            continue
        res = align_map(chosen[key], chosen[e], rr[0]["seq_type"])     # E. coli index -> own index
        if not res or res[2] < 0.5:
            continue
        to_ecoli = {o: ec for ec, o in res[0].items()}
        f = numbering[key][1]
        ents = []
        for r in rr:
            if r["pos"] == "" or int(r["pos"]) <= 0 or not r["ref"].isalpha() or len(r["ref"]) != 1:
                continue
            i = f(int(r["pos"]))
            if i is None or i not in to_ecoli:
                continue
            ents.append((r, int(r["pos"]), to_ecoli[i] + 1))
        for x, px, _ in ents:
            cands = []
            for y, py, ey in ents:
                if y is x or py == px or abs(py - ey) < min_offset or abs(px - ey) > near:
                    continue
                same_alt = (x["ref"], x["alt"]) == (y["ref"], y["alt"])
                cands.append((abs(px - ey), not same_alt, py, y, ey))
            if not cands:
                continue
            # the nearest candidate wins; at the same distance the one with the same change
            # A different change counts only at an exact number match, and only on nucleotide
            # references: with four bases a matching base is weak evidence, with twenty residues
            # the pair is more likely two real neighbouring mutations. So on proteins the choice
            # is made among the same-change candidates alone, otherwise a nearer candidate with
            # another change would hide a same-change one further away.
            if x["seq_type"] != "nucleotide":
                cands = [c for c in cands if not c[1]]
            else:
                cands = [c for c in cands if not c[1] or c[0] == 0]
            if not cands:
                continue
            d, alt_differs, _, y, ey = min(cands, key=lambda c: c[:3])
            if x["seq_type"] == "nucleotide":
                kind = ("possible_ecoli_numbered_entry_at_site_of" if alt_differs
                        else "possible_ecoli_numbered_duplicate_of")
                add_issue(x, f"{kind}:{y['symbol']} (E. coli {ey})")
                found.append(f"{key[0]}:{key[1]} {x['symbol']} ~ {y['symbol']}")
            else:
                review.append(dict(db=key[0], ref=key[1], genus=x["genus"], gene=x["gene"],
                                   entry=x["symbol"], near=y["symbol"], ecoli=ey))
    info["liftover.possible E. coli-numbered duplicates"] = found
    info["_duplicate_review"] = review


# ------------------------------------------------------------------ summary
def table(head, rows):
    lines = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    lines += ["| " + " | ".join(str(x) for x in r) + " |" for r in rows]
    return "\n".join(lines)


def summarise(rows, info, dbs, pair_stats=(), num_stats=()):
    md = ["# Mutation databases – probe", ""]
    md.append("## Format details found\n")
    for k, v in info.items():
        if k.startswith("_"):
            continue
        md.append(f"- **{k}**: `{json.dumps(v, ensure_ascii=False)[:1500]}`")
    md.append("")
    md.append("## Entries by kind\n")
    kinds = sorted({(r["seq_type"], r["kind"]) for r in rows})
    md.append(table(["seq_type", "kind"] + dbs,
                    [[st, k] + [sum(1 for r in rows if r["db"] == db and r["seq_type"] == st
                                    and r["kind"] == k) for db in dbs] for st, k in kinds]))
    md.append("\n## Reference check (stated ref residue at the stated position of the own reference)\n")
    def cls(x):
        return x.split(":")[0]
    checks = sorted({cls(r["ref_check"]) for r in rows})
    md.append(table(["result"] + dbs,
                    [[c] + [sum(1 for r in rows if r["db"] == db and cls(r["ref_check"]) == c)
                            for db in dbs] for c in checks]))
    md.append("\nMismatches by database and gene (first 15):\n")
    mm = Counter((r["db"], r["genus"], r["gene"]) for r in rows if r["ref_check"].startswith("mismatch"))
    md.append(table(["db", "genus", "gene", "n"], [[*k, n] for k, n in mm.most_common(15)]))
    md.append("\nUnparsed (kind = other), first 15:\n")
    oth = [r for r in rows if r["kind"].endswith("other")]
    md.append(table(["db", "taxon", "symbol", "extra"],
                    [[r["db"], r["taxon"], r["symbol"], r["extra"][:80]] for r in oth[:15]]))

    md.append("\n## Genera\n")
    gen = Counter((r["genus"], r["db"]) for r in rows)
    genera = sorted({g for g, _ in gen}, key=lambda g: -sum(gen[(g, db)] for db in dbs))
    md.append(table(["genus"] + dbs, [[f"*{g}*"] + [gen[(g, db)] for db in dbs] for g in genera]))

    # name-based comparison: substitutions only, genus + gene key + seq type + pos + ref + alt
    md.append("\n## Name-based comparison (no alignment; substitutions only)\n")
    subs = [r for r in rows if r["kind"] in ("substitution", "promoter_substitution",
                                             "combination_substitution") and r["pos"] != ""]
    full = defaultdict(set)
    site = defaultdict(set)
    for r in subs:
        full[(r["genus"], r["gene_key"], r["seq_type"], r["pos"], r["ref"], r["alt"])].add(r["db"])
        site[(r["genus"], r["gene_key"], r["seq_type"], r["pos"])].add(r["db"])
    pat = Counter("+".join(sorted(v)) for v in full.values())
    md.append("Distinct changes (genus, gene, position, ref, alt) by the set of databases listing them:\n")
    md.append(table(["databases", "changes"], pat.most_common()))
    pat_s = Counter("+".join(sorted(v)) for v in site.values())
    md.append("\nDistinct positions (genus, gene, position) by database set:\n")
    md.append(table(["databases", "positions"], pat_s.most_common()))
    # genes shared by name, with how many of their positions are shared
    md.append("\nGenes present in at least two databases (by genus and gene key): positions per database "
              "and positions shared by all of them\n")
    gp = defaultdict(lambda: defaultdict(set))
    for (g, k, st, p), v in site.items():
        for db in v:
            gp[(g, k, st)][db].add(p)
    rr = []
    for (g, k, st), per in sorted(gp.items()):
        if len(per) < 2:
            continue
        shared = set.intersection(*per.values())
        rr.append([f"*{g}*", k, st] + [len(per.get(db, ())) or "" for db in dbs] + [len(shared)])
    md.append(table(["genus", "gene", "type"] + dbs + ["shared by all listed"], rr))
    md.append("\n## After liftover (positions carried over to one anchor reference per gene)\n")
    md.append("Lift result by database:\n")
    lc = sorted({r["lift_check"].split(":")[0] for r in rows})
    md.append(table(["lift_check"] + dbs, [[c] + [sum(1 for r in rows if r["db"] == db and
                                                    r["lift_check"].split(":")[0] == c) for db in dbs]
                                           for c in lc]))
    lsubs = [r for r in subs if r["lifted_pos"] != ""]
    lfull, lsite = defaultdict(set), defaultdict(set)
    for r in lsubs:
        lfull[(r["genus"], r["gene_key"], r["seq_type"], r["lifted_pos"], r["ref"], r["alt"])].add(r["db"])
        lsite[(r["genus"], r["gene_key"], r["seq_type"], r["lifted_pos"])].add(r["db"])
    md.append("\nDistinct changes after liftover, by database set (compare with the name-based table):\n")
    md.append(table(["databases", "changes"], Counter("+".join(sorted(v)) for v in lfull.values()).most_common()))
    md.append("\nDistinct positions after liftover:\n")
    md.append(table(["databases", "positions"], Counter("+".join(sorted(v)) for v in lsite.values()).most_common()))
    lgp = defaultdict(lambda: defaultdict(set))
    for (g, k, st, p), v in lsite.items():
        for db in v:
            lgp[(g, k, st)][db].add(p)
    rr = []
    for key in sorted(set(gp) | set(lgp)):
        per, lper = gp.get(key, {}), lgp.get(key, {})
        if len(lper) < 2:
            continue
        before = len(set.intersection(*per.values())) if len(per) > 1 else 0
        after = len(set.intersection(*lper.values()))
        if after != before:
            rr.append([f"*{key[0]}*", key[1], key[2]] + [len(lper.get(db, ())) or "" for db in dbs]
                      + [before, after])
    md.append("\nGenes where liftover changed the number of positions shared by all listed databases:\n")
    md.append(table(["genus", "gene", "type"] + dbs + ["shared before", "shared after"], rr))
    sp = info.get("_species")
    if sp:
        md.append("\n## Genus and species level\n")
        md.append("The same liftover with the groups formed by species instead of genus (labels reduced "
                  "to 'Genus species'; genus-only labels mapped by argeement/species_aliases.yaml). "
                  "Species listed under `pools` are compared as one. AMRFinderPlus and PointFinder "
                  "label their Campylobacter entries by genus only, so C. jejuni and C. coli cannot be "
                  "separated there. "
                  "Changes / positions per database set:\n")
        combos = sorted({k for lv in sp["levels"].values() for c in lv for k in c},
                        key=lambda k: (-k.count("+"), k))
        md.append(table(["databases"] + list(sp["levels"]),
                        [[k] + [f"{lv[0].get(k, 0)} / {lv[1].get(k, 0)}" for lv in sp["levels"].values()]
                         for k in combos] + [["groups"] + list(sp["groups"].values())]))
        md.append("\nGenus-only labels and the species they were mapped to:\n")
        md.append(table(["label", "species"], [[k, v] for k, v in sp["genus_only_labels"].items()]))
        if info.get("_species_unmapped"):
            md.append("\nLabels that could not be mapped to a species (they stay as their own group; add "
                      "them to argeement/species_aliases.yaml if they name a species): "
                      + ", ".join(f"`{x}`" for x in info["_species_unmapped"]) + "\n")
        md.append("\nOther labels rewritten by the alias table (serovars, collective names, corrections):\n")
        md.append(table(["label", "species"], [[k, v] for k, v in sp.get("rewritten_labels", {}).items()]))
    md.append("\n## Flagged entries\n")
    md.append("Entries of references with ambiguous numbering (tied candidates that put the sites on "
              "different bases; not lifted over):\n")
    amb = Counter((r["db"], r["genus"], r["gene"], r["ref_id"], r["numbering"]) for r in rows
                  if r["lift_check"] == "ambiguous_numbering")
    md.append(table(["db", "genus", "gene", "reference", "numbering", "entries"],
                    [[d, f"*{g}*", ge, ref, lab, n] for (d, g, ge, ref, lab), n in sorted(amb.items())]))
    md.append("\nReferences that already carry the listed alternative at the stated position "
              "(ref_check alt_in_ref; a tool reading the raw coordinate calls wild type mutant or "
              "never sees the change):\n")
    ain = defaultdict(list)
    for r in rows:
        if r["ref_check"] == "alt_in_ref":
            ain[(r["db"], r["genus"], r["gene"], r["ref_id"])].append(r["symbol"])
    md.append(table(["db", "genus", "gene", "reference", "entries"],
                    [[d, f"*{g}*", ge, ref, ", ".join(v)] for (d, g, ge, ref), v in sorted(ain.items())]))
    md.append("\nProtein entries within 2 residues of the E. coli number of another entry with the "
              "same change (for manual review; not flagged, neighbouring real mutations are common):\n")
    md.append(table(["db", "genus", "gene", "reference", "entry", "near", "E. coli position"],
                    [[x["db"], f"*{x['genus']}*", x["gene"], x["ref"], x["entry"], x["near"], x["ecoli"]]
                     for x in info.get("_duplicate_review", [])]))
    md.append("\nOther issues:\n")
    md.append(table(["db", "genus", "gene", "symbol", "issues"],
                    [[r["db"], f"*{r['genus']}*", r["gene"], r["symbol"], r["issues"]]
                     for r in rows if r["issues"]]))
    md.append("\n## rRNA strand evidence\n")
    md.append("Per rRNA reference: own sites fitting the stored / reversed sequence, the 16S 515F "
              "motif, tolerant alignment score against the E. coli rRNA, and the decision.\n")
    md.append(table(["reference", "genus", "gene", "sites", "ok stored", "ok reversed", "motif stored",
                     "motif reversed", "score stored", "score reversed", "turned", "evidence"],
                    [[x["ref"][:60], f"*{x['genus']}*", x["gene"], x["sites"], x["ok_stored"], x["ok_reversed"],
                      "" if x["motif_stored"] is None else x["motif_stored"],
                      "" if x["motif_reversed"] is None else x["motif_reversed"],
                      "" if x["score_stored"] is None else int(x["score_stored"]),
                      "" if x["score_reversed"] is None else int(x["score_reversed"]),
                      "yes" if x["turned"] else "", x["evidence"]] for x in info.get("_strand_evidence", [])]))
    md.append("\n## Numbering of the entries relative to their own reference\n")
    md.append("References whose entries do not use the plain numbering of the reference sequence "
              "(own = position n is residue n; offset:+k = residue n+k; cds_leader:+k = the file starts k "
              "codons before the start codon, positions count from the start codon; ecoli = positions of the "
              "E. coli homologue; own|ecoli = both fit equally, ambiguous; anchor = the positions fit the "
              "anchor reference of the gene directly; unresolved = none of these fits >= 80% of the "
              "distinct tested sites).\n")
    md.append(table(["db", "genus", "gene", "reference", "numbering", "sites", "ok (own)", "ok (chosen)"],
                    [[x["db"], f"*{x['genus']}*", x["gene"], x["ref"], x["numbering"], x["testable"],
                      "–" if x["ok_own"] is None else x["ok_own"], x["ok_chosen"]]
                     for x in sorted(num_stats, key=lambda x: (x["numbering"], x["db"], x["genus"], x["gene"]))]))
    md.append("\n## Reference pairs: identity, coverage and numbering offset\n")
    md.append("offset = anchor position − own position for the mutation positions (most common first); "
              "only pairs with an offset other than 0 or identity below 90% are listed.\n")
    sel = [p for p in pair_stats if set(p["offsets"]) - {0} or p["identity"] < 90]
    md.append(table(["genus", "gene", "type", "anchor", "ref", "len a/r", "identity %", "coverage", "strand",
                     "numbering", "offsets"],
                    [[f"*{p['genus']}*", p["gene"], p["seq_type"], p["anchor"][:60], p["ref"][:60],
                      f"{p['len_anchor']}/{p['len_ref']}", p["identity"], p["coverage"], p["strand"],
                      p["numbering"],
                      ", ".join(f"{k:+d}×{v}" for k, v in p["offsets"].items())] for p in sel]))
    return "\n".join(md) + "\n"


def mut_id(r):
    """Stable key of an entry: 'M-' + the first 16 hex digits of the SHA-256 of
    db, ref_id, symbol (the database's own notation), alt (one alternative) and kind, joined by tabs.
    The same database version gives the same keys on every machine; the key reveals nothing of
    the entry."""
    import hashlib
    raw = "\t".join((r["db"], r["ref_id"], r["symbol"], r["alt"], r["kind"]))
    return "M-" + hashlib.sha256(raw.encode()).hexdigest()[:16].upper()


def mark_alt_in_ref(rows, info):
    """'alt_in_ref': the own reference already carries the listed alternative at the stated
    position (the 'mismatch:<found>' of the reference check equals the alternative). A tool that
    reads the raw reference coordinate then calls every wild-type genome mutant (CARD/RGI) or
    never sees the change (PointFinder, which reports differences from its reference).
    AMRFinderPlus protein entries get the same label in their own check (several candidates)."""
    n = Counter()
    for r in rows:
        alt, ref = r["alt"], r["ref"]
        if (r["ref_check"].startswith("mismatch:") and alt.isalpha() and ref.isalpha()
                and len(alt) == len(ref) and r["ref_check"].split(":", 1)[1] == alt):
            r["ref_check"] = "alt_in_ref"
            n[r["db"]] += 1
    info["reference check.alt_in_ref by database"] = dict(sorted(n.items()))


TABLES = {
    "mutation_references": ["ref_key", "db", "ref_id", "taxon", "genus", "species", "gene", "gene_key",
                            "seq_type", "length", "leader_codons", "numbering", "strand_turned",
                            "strand_evidence", "anchor", "species_anchor", "entries"],
    "mutation_entries": ["entry_id", "mut_id", "ref_key", "db", "symbol", "kind", "pos", "ref", "alt", "ref_check",
                         "numbering", "lifted_pos", "lift_check", "genus_site", "species_lifted_pos",
                         "species_lift_check", "species_site", "extra"],
    "mutation_sites": ["site_id", "level", "group", "gene_key", "seq_type", "anchor", "lifted_pos",
                       "databases", "changes", "entries"],
    "mutation_issues": ["scope", "id", "db", "type", "detail", "related"],
}


def write_tables(out, rows, info):
    """The four relational tables: references, entries (one row per entry and alternative; the
    entry_id is the row number of mutations.tsv), lifted sites (genus and species level) and
    issues (entry and reference level)."""
    ref_key = lambda r: f"{r['db']}:{r['ref_id']}"
    ids = [f"E{i:05d}" for i in range(1, len(rows) + 1)]
    strand = {x["ref"]: x for x in info.get("_strand_evidence", [])}
    refs = {}
    for r in rows:
        k = ref_key(r)
        if k not in refs:
            ev = strand.get(k, {})
            refs[k] = dict(ref_key=k, db=r["db"], ref_id=r["ref_id"], taxon=r["taxon"], genus=r["genus"],
                           species=r["species"], gene=r["gene"], gene_key=r["gene_key"],
                           seq_type=r["seq_type"],
                           length="/".join(str(len(x)) for x in REFSEQ.get((r["db"], r["ref_id"]), [])),
                           leader_codons=LEADER.get((r["db"], r["ref_id"]), "") or "",
                           numbering=r["numbering"], strand_turned="yes" if ev.get("turned") else "",
                           strand_evidence=ev.get("evidence", ""), anchor=r["anchor"],
                           species_anchor=r["species_anchor"], entries=0)
        refs[k]["entries"] += 1
    sites = {}

    def site(level, group, r, pos_field, anchor_field):
        if r[pos_field] == "":
            return ""
        sid = f"{level}:{group}:{r['gene_key']}:{r['seq_type']}:{r[pos_field]}"
        x = sites.setdefault(sid, dict(site_id=sid, level=level, group=group, gene_key=r["gene_key"],
                                       seq_type=r["seq_type"], anchor=r[anchor_field],
                                       lifted_pos=r[pos_field], databases=set(), changes=set(), entries=0))
        x["databases"].add(r["db"])
        x["changes"].add(f"{r['ref']}>{r['alt']}")
        x["entries"] += 1
        return sid

    entries, issues = [], []
    by_sym = {}
    for eid, r in zip(ids, rows):
        by_sym.setdefault((r["db"], r["ref_id"], r["symbol"]), eid)
    for eid, r in zip(ids, rows):
        entries.append(dict(entry_id=eid, mut_id=r["mut_id"], ref_key=ref_key(r), db=r["db"], symbol=r["symbol"],
                            kind=r["kind"], pos=r["pos"], ref=r["ref"], alt=r["alt"],
                            ref_check=r["ref_check"], numbering=r["numbering"], lifted_pos=r["lifted_pos"],
                            lift_check=r["lift_check"],
                            genus_site=site("genus", r["genus"], r, "lifted_pos", "anchor"),
                            species_lifted_pos=r["species_lifted_pos"],
                            species_lift_check=r["species_lift_check"],
                            species_site=site("species", r["species"], r, "species_lifted_pos",
                                              "species_anchor"),
                            extra=r["extra"]))
        for t in [x for x in r["issues"].split("; ") if x]:
            typ = re.split(r"[:\s(]", t, 1)[0]
            det = t[len(typ):].lstrip(" :")
            if det.startswith("(") and det.endswith(")"):
                det = det[1:-1]
            rel = (by_sym.get((r["db"], r["ref_id"], det.split(" ")[0]))
                   if typ.endswith(("duplicate_of", "entry_at_site_of")) else "")
            issues.append(dict(scope="entry", id=eid, db=r["db"], type=typ, detail=det, related=rel or ""))
        if r["ref_check"] == "alt_in_ref":
            issues.append(dict(scope="entry", id=eid, db=r["db"], type="alt_in_ref",
                               detail=f"{r['symbol']}: the reference carries {r['alt']} at {r['pos']}"))
        if r["lift_check"] == "ambiguous_numbering":
            issues.append(dict(scope="entry", id=eid, db=r["db"], type="ambiguous_numbering",
                               detail=r["numbering"]))
    for x in info.get("_duplicate_review", []):
        issues.append(dict(scope="entry", id=by_sym.get((x["db"], x["ref"], x["entry"]), ""), db=x["db"],
                           type="review_near_ecoli_number",
                           detail=f"{x['entry']} within 2 of the E. coli number {x['ecoli']} of {x['near']}",
                           related=by_sym.get((x["db"], x["ref"], x["near"]), "")))
    for k, v in sorted(refs.items()):
        if v["leader_codons"] and v["numbering"].startswith("cds_leader"):
            # the entries use protein numbering, the tool tests file codons: wrong site
            issues.append(dict(scope="reference", id=k, db=v["db"], type="cds_leader",
                               detail=f"{v['leader_codons']} codons before the start codon; the entries "
                                      f"use protein numbering, the tool numbers codons from the first "
                                      f"base of the file"))
        elif v["leader_codons"]:
            # the entries follow the file's numbering, as the tool does: consistent, informational
            issues.append(dict(scope="reference", id=k, db=v["db"], type="file_starts_before_start_codon",
                               detail=f"first in-frame start codon {v['leader_codons']} codons in; the "
                                      f"entries follow the file's numbering, as the tool does (the "
                                      f"start codon found may be an internal Met if the file begins "
                                      f"inside the gene)"))
    for w in info.get("pointfinder.files whose record names another gene (not used)", []):
        path, _, det = w.partition(": ")
        sp_, _, fname = path.partition("/")
        stem = f"{sp_}/{Path(fname).stem.replace('-', '_')}"
        hit = [k for k in refs if k.startswith("pointfinder:")
               and k.split(":", 1)[1].split("#")[0].replace("-", "_") == stem]
        for k in hit or [f"pointfinder:{path}"]:
            # the entries of the file are kept as a reference without sequence (ref_check no_ref)
            issues.append(dict(scope="reference" if hit else "file", id=k, db="pointfinder",
                               type="file_holds_other_gene", detail=f"{fname}: {det}"))
    for name, data in (("mutation_references", [refs[k] for k in sorted(refs)]),
                       ("mutation_entries", entries),
                       ("mutation_sites", [dict(v, databases="+".join(sorted(v["databases"])),
                                                changes=",".join(sorted(v["changes"])))
                                           for _, v in sorted(sites.items())]),
                       ("mutation_issues", sorted(issues, key=lambda x: (x["type"], x["db"], x["id"])))):
        with open(out / f"{name}.tsv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=TABLES[name], delimiter="\t", lineterminator="\n",
                               extrasaction="ignore")
            w.writeheader()
            w.writerows(data)
    return {"references": len(refs), "entries": len(entries), "sites": len(sites), "issues": len(issues)}


PUBLIC_TABLES = {
    "mut_references": ["ref_id", "db_id", "source_id", "species", "gene_key", "seq_type", "numbering",
                       "strand_turned", "anchor_ref_id", "species_anchor_ref_id", "n_entries"],
    "mut_sites": ["site_id", "level", "group_name", "gene_key", "seq_type", "anchor_ref_id", "n_databases"],
    "mut_changes": ["change_id", "change_key", "site_id", "n_databases"],
    "mut_entries": ["meid", "db_id", "mut_id", "ref_id", "kind"],
    "mut_entry_changes": ["meid", "change_id"],
    "mut_issues": ["issue_id", "type", "meid", "ref_id", "related_meid", "note"],
}
# notes that carry no database content (evidence, numbering labels, codon counts)
_NOTE_TYPES = ("stored_reverse_complement", "strand_label_contradicts_sequence", "ambiguous_numbering")
DB_ORDER = ("amrfinder", "card", "resfinder", "disinfinder", "pointfinder")


def _h(prefix, *parts):
    import hashlib
    return prefix + hashlib.sha256("\t".join(parts).encode()).hexdigest()[:16].upper()


def public_tables(src, dst, db_ids=None):
    """The exported form of the mutation tables in src, normalised like the gene export:
    integer keys, one row per database entry (repeated listings merged), one row per distinct
    mutation (mut_changes: lifted position + change, stable change_key), and a link table between
    them. Keys and correspondences only, no database content (no symbols, positions, bases,
    residues, names or sequences). db_ids: db -> db_id of the export's databases table."""
    src, dst = Path(src), Path(dst)
    rd = lambda n: list(csv.DictReader(open(src / f"{n}.tsv", newline=""), delimiter="\t"))
    refs, ents, iss, sites = (rd("mutation_references"), rd("mutation_entries"), rd("mutation_issues"),
                              rd("mutation_sites"))
    if db_ids is None:
        present = {r["db"] for r in refs}
        db_ids = {d: i for i, d in enumerate([d for d in DB_ORDER if d in present], 1)}
    ref_id = {k: i for i, k in enumerate(sorted(r["ref_key"] for r in refs), 1)}
    site_of = {s_["site_id"]: s_ for s_ in sites}
    site_key = lambda sid: (site_of[sid]["level"], site_of[sid]["group"], site_of[sid]["gene_key"],
                            site_of[sid]["seq_type"], int(site_of[sid]["lifted_pos"]))
    site_id = {sid: i for i, sid in enumerate(sorted(site_of, key=site_key), 1)}
    # distinct mutations: lifted site + change; stable key from the anchor and the change
    changes = {}
    links = set()
    entries = {}
    for e in ents:
        entries.setdefault(e["mut_id"], (e["db"], e["ref_key"], e["kind"]))
        for f in ("genus_site", "species_site"):
            sid = e[f]
            if not sid:
                continue
            x = site_of[sid]
            ck = _h("C-", x["level"], x["group"], x["gene_key"], x["seq_type"], x["anchor"],
                    x["lifted_pos"], e["ref"], e["alt"])
            changes.setdefault(ck, dict(site=sid, dbs=set()))["dbs"].add(e["db"])
            links.add((e["mut_id"], ck))
    change_id = {k: i for i, k in enumerate(sorted(changes), 1)}
    meid = {m: i for i, m in enumerate(sorted(entries, key=lambda m: (db_ids[entries[m][0]], m)), 1)}
    to_mut = {e["entry_id"]: e["mut_id"] for e in ents}
    rows = {}
    rows["mut_references"] = [dict(ref_id=ref_id[r["ref_key"]], db_id=db_ids[r["db"]], source_id=r["ref_id"],
                                   species=r["species"], gene_key=r["gene_key"], seq_type=r["seq_type"],
                                   numbering=r["numbering"], strand_turned=r["strand_turned"],
                                   anchor_ref_id=ref_id.get(r["anchor"], ""),
                                   species_anchor_ref_id=ref_id.get(r["species_anchor"], ""),
                                   n_entries=sum(1 for m, v in entries.items() if v[1] == r["ref_key"]))
                              for r in sorted(refs, key=lambda r: ref_id[r["ref_key"]])]
    rows["mut_sites"] = [dict(site_id=site_id[sid], level=site_of[sid]["level"], group_name=site_of[sid]["group"],
                              gene_key=site_of[sid]["gene_key"], seq_type=site_of[sid]["seq_type"],
                              anchor_ref_id=ref_id.get(site_of[sid]["anchor"], ""),
                              n_databases=len(site_of[sid]["databases"].split("+")))
                         for sid in sorted(site_of, key=lambda x: site_id[x])]
    rows["mut_changes"] = [dict(change_id=change_id[k], change_key=k, site_id=site_id[v["site"]],
                                n_databases=len(v["dbs"])) for k, v in sorted(changes.items())]
    rows["mut_entries"] = [dict(meid=meid[m], db_id=db_ids[v[0]], mut_id=m, ref_id=ref_id[v[1]], kind=v[2])
                           for m, v in sorted(entries.items(), key=lambda kv: meid[kv[0]])]
    rows["mut_entry_changes"] = [dict(meid=meid[m], change_id=change_id[c])
                                 for m, c in sorted(links, key=lambda t: (meid[t[0]], change_id[t[1]]))]
    out_i = set()
    for x in iss:
        m = meid.get(to_mut.get(x["id"], "")) if x["scope"] == "entry" else ""
        r = ref_id.get(x["id"], "") if x["scope"] == "reference" else ""
        rel = meid.get(to_mut.get(x.get("related", ""), ""), "")
        if x["type"] in _NOTE_TYPES:
            note = x["detail"]
        elif x["type"] in ("cds_leader", "file_starts_before_start_codon"):
            note = x["detail"].split(";")[0]
        elif x["type"] == "file_holds_other_gene":
            note = "the reference file holds a record of another gene"
        else:
            note = ""
        if x["scope"] == "file":
            note = f"file {x['id'].split(':', 1)[-1]}: {note}"
        out_i.add((x["type"], m or "", r or "", rel or "", note))
    rows["mut_issues"] = [dict(issue_id=i, type=t[0], meid=t[1], ref_id=t[2], related_meid=t[3], note=t[4])
                          for i, t in enumerate(sorted(out_i, key=lambda t: (t[0], str(t[1]).zfill(9),
                                                                              str(t[2]).zfill(9), t[4])), 1)]
    dst.mkdir(parents=True, exist_ok=True)
    for name, cols in PUBLIC_TABLES.items():
        with open(dst / f"{name}.tsv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows[name])
    return {n: len(v) for n, v in rows.items()}


def reset():
    """Clear the per-run reference tables (the alignment caches are keyed by sequence and stay)."""
    REFSEQ.clear()
    REFORIGIN.clear()
    LEADER.clear()


def run(out, amrfinder=None, card=None, pointfinder=None):
    """Parse the given databases, lift the positions over and write the outputs to out.
    Returns the counts written to counts.json."""
    reset()
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    info, rows, dbs = {}, [], []
    for db, path, fn in (("amrfinder", amrfinder, probe_amrfinder), ("card", card, probe_card),
                         ("pointfinder", pointfinder, probe_pointfinder)):
        if not path:
            continue
        got = fn(path, info)
        print(f"{db}: {len(got)} rows", file=sys.stderr)
        rows += got
        dbs.append(db)
    for r in rows:
        r["mut_id"] = mut_id(r)
    mark_alt_in_ref(rows, info)
    pair_stats, num_stats = liftover(rows, info)
    # species level (pooled species compared as one; columns species*)
    aliases = load_species_aliases()
    sp_rows, _ = species_liftover(rows, aliases, pooled=True)
    for r, c in zip(rows, sp_rows):
        r["species"], r["species_anchor"] = c["genus"], c["anchor"]
        r["species_lifted_pos"], r["species_lift_check"] = c["lifted_pos"], c["lift_check"]
    def plain(t):
        w = [x for x in re.split(r"[\s_]+", str(t).strip()) if x]
        return " ".join([w[0][:1].upper() + w[0][1:].lower()] + [x.lower() for x in w[1:2]]) if w else ""
    genus_only = sorted({r["taxon"] for r in rows
                         if len([x for x in re.split(r"[\s_]+", str(r["taxon"]).strip()) if x]) < 2})
    rewritten = sorted({(r["taxon"], species_of(r["taxon"], aliases, False)) for r in rows
                        if r["taxon"] not in genus_only
                        and species_of(r["taxon"], aliases, False) != plain(r["taxon"])})
    unmapped = sorted({species_of(r["taxon"], aliases, False) for r in rows
                       if len(species_of(r["taxon"], aliases, False).split(" ")) < 2
                       or species_of(r["taxon"], aliases, False).split(" ")[1] in
                       ("mutant", "sp", "spp", "mutants", "serovars", "unspecified)")})
    info["_species_unmapped"] = unmapped
    info["_species"] = dict(
        levels={"genus": overlap(rows), "species": overlap(sp_rows)},
        genus_only_labels={t: species_of(t, aliases, False) for t in genus_only},
        rewritten_labels=dict(rewritten),
        groups={"genus": len({(r["genus"], r["gene_key"], r["seq_type"]) for r in rows}),
                "species": len({(r["genus"], r["gene_key"], r["seq_type"]) for r in sp_rows})})
    with open(out / "ref_pairs.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        cols = ("genus", "gene", "seq_type", "anchor", "ref", "len_anchor", "len_ref", "identity",
                "coverage", "strand", "numbering")
        w.writerow(list(cols) + ["offsets"])
        for p in pair_stats:
            w.writerow([p[k] for k in cols] + [json.dumps(p["offsets"])])
    with open(out / "mutations.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    (out / "summary.md").write_text(summarise(rows, info, dbs, pair_stats, num_stats))
    (out / "info.json").write_text(json.dumps(info, indent=1, ensure_ascii=False, default=str))
    tables = write_tables(out, rows, info)
    shutil.copy(SPECIES_ALIASES_FILE, out / "species_aliases.yaml")      # the table these results used
    counts = dict(databases=dbs, tables=tables,
                  rows={db: sum(1 for r in rows if r["db"] == db) for db in dbs},
                  references={db: len({r["ref_id"] for r in rows if r["db"] == db}) for db in dbs})
    (out / "counts.json").write_text(json.dumps(counts, indent=2))
    print(f"written: {out}/mutations.tsv, {out}/summary.md", file=sys.stderr)
    return counts
