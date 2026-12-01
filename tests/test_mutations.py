"""Mutation module, end to end on a small synthetic data set (no real database content).

The same E. coli GyrA-like protein is listed by all three databases with the changes S83L and
D87N, each in its own native format:
  AMRFinderPlus  AMRProt.fa '|mutation|' record + AMRProt-mutation.tsv; one entry is written with
                 a symbol position that differs from the mutation_position column (the column wins)
  CARD           card.json protein variant model with a 'single resistance variant' parameter
  PointFinder    escherichia_coli/gyrA.fsa (nucleotide) + resistens-overview.txt (codon positions)
Expected: every entry checks out on its own reference, is lifted to the anchor without change,
and both changes are found in all three databases; the outputs use LF line endings and do not
depend on the hash seed.
"""
import csv
import json
import os
import random
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import contextlib  # noqa: E402
import io  # noqa: E402
from argeement.mutations import run as _run  # noqa: E402


def run(*a, **k):
    """The module, with its progress messages and warnings kept out of the test output (some
    synthetic data sets deliberately lack AMRProt-mutation.tsv)."""
    with contextlib.redirect_stderr(io.StringIO()):
        return _run(*a, **k)

AA = "ACDEFGHIKLMNPQRSTVWY"
CODON = {"A": "GCT", "C": "TGT", "D": "GAT", "E": "GAA", "F": "TTT", "G": "GGT", "H": "CAT",
         "I": "ATT", "K": "AAA", "L": "CTG", "M": "ATG", "N": "AAT", "P": "CCG", "Q": "CAG",
         "R": "CGT", "S": "TCT", "T": "ACC", "V": "GTT", "W": "TGG", "Y": "TAT"}

rng = random.Random(7)
prot = list("M" + "".join(rng.choice(AA) for _ in range(199)))
prot[82], prot[86] = "S", "D"          # residues 83 and 87
prot = "".join(prot)
nt = "".join(CODON[a] for a in prot) + "TAA"

T = Path(tempfile.mkdtemp())
a, c, p = T / "amrfinder", T / "card", T / "pointfinder" / "escherichia_coli"
for d in (a, c, p):
    d.mkdir(parents=True)

# AMRFinderPlus
(a / "AMRProt.fa").write_text(
    f">WP_900000001.1:83:gyrA_S83L|1|1|gyrA|gyrA|mutation|2|||gyrA_mut\n{prot}\n")
(a / "AMRProt-mutation.tsv").write_text(
    "#taxgroup\taccession_version\tmutation_position\tstandard_mutation_symbol\t"
    "reported_mutation_symbol\tclass\tsubclass\tmutated_protein_name\n"
    "Escherichia\tWP_900000001.1\t83\tgyrA_S83L\tgyrA_S83L\tQUINOLONE\tQUINOLONE\tGyrA\n"
    # symbol in another numbering (+1); the mutation_position column (87) must be used
    "Escherichia\tWP_900000001.1\t87\tgyrA_D88N\tgyrA_D88N\tQUINOLONE\tQUINOLONE\tGyrA\n")

# CARD
card = {"_version": "9.9.9", "1": {
    "model_type": "protein variant model", "ARO_accession": "9000001",
    "model_name": "Escherichia coli gyrA conferring resistance to fluoroquinolones",
    "model_sequences": {"sequence": {"1": {
        "protein_sequence": {"sequence": prot},
        "NCBI_taxonomy": {"NCBI_taxonomy_name": "Escherichia coli"}}}},
    "model_param": {"snp": {"param_type": "single resistance variant",
                            "param_value": {"1": "S83L", "2": "D87N"}}}}}
(c / "card.json").write_text(json.dumps(card))

# PointFinder
(p / "gyrA.fsa").write_text(f">gyrA\n{nt}\n")
(p / "resistens-overview.txt").write_text(
    "#Gene_ID\tGene_name\tCodon_pos\tRef_nuc\tRef_codon\tRes_codon\tResistance\tPMID\tMechanism\t"
    "Notes\tRequired_mut\n"
    "gyrA\tgyrA\t83\tTCT\tS\tL\tCiprofloxacin\t1\t\t\t\n"
    "gyrA\tgyrA\t87\tGAT\tD\tN\tCiprofloxacin\t1\t\t\t\n")

out = T / "out"
counts = run(out, amrfinder=a, card=c, pointfinder=T / "pointfinder")
rows = list(csv.DictReader(open(out / "mutations.tsv", newline=""), delimiter="\t"))
fail = []
if counts["rows"] != {"amrfinder": 2, "card": 2, "pointfinder": 2}:
    fail.append(f"row counts: {counts['rows']}")
for r in rows:
    if r["ref_check"] != "ok":
        fail.append(f"ref_check {r['db']} {r['symbol']}: {r['ref_check']}")
    if r["lift_check"] != "same_ref":
        fail.append(f"lift_check {r['db']} {r['symbol']}: {r['lift_check']}")
d88 = [r for r in rows if r["symbol"] == "gyrA_D88N"]
if not d88 or d88[0]["pos"] != "87" or "symbol position 88" not in d88[0]["extra"]:
    fail.append(f"mutation_position column not used: {d88}")
seen = defaultdict(set)
for r in rows:
    seen[(r["genus"], r["gene_key"], r["lifted_pos"], r["ref"], r["alt"])].add(r["db"])
three = {k for k, v in seen.items() if v == {"amrfinder", "card", "pointfinder"}}
if three != {("Escherichia", "gyra", "83", "S", "L"), ("Escherichia", "gyra", "87", "D", "N")}:
    fail.append(f"three-way changes: {sorted(three)}")
for f in ("mutations.tsv", "ref_pairs.tsv", "summary.md", "info.json", "counts.json"):
    if not (out / f).exists():
        fail.append(f"missing output {f}")

# --- PointFinder reference with a 5' leader (the klebsiella/rpsL.fsa situation) -------------
# RpsL-like protein with Lys43 and Lys88; AMRFinderPlus stores the protein (true numbering), the
# PointFinder file starts with a 12-nt leader, its entries K43T and K88R use protein numbering
# while the file codons 43 and 88 are Thr39 and Gly84. Expected: numbering 'cds_leader:+4'
# (not 'ecoli', not unresolved), both entries lifted onto Lys43/Lys88 of the anchor.
rps = list("M" + "".join(rng.choice(AA) for _ in range(122)))
rps[42], rps[87], rps[38], rps[83] = "K", "K", "T", "G"
rps = "".join(rps)
L = Path(tempfile.mkdtemp())
la, lp = L / "amrfinder", L / "pointfinder" / "klebsiella"
la.mkdir(parents=True)
lp.mkdir(parents=True)
# the same protein as E. coli RpsL (identical numbering in the two species, as in reality): the
# E. coli candidate then ties with the leader and places the sites on the same bases -> one
# answer, labelled by the structural one (cds_leader), not 'ecoli'
(la / "AMRProt.fa").write_text(
    f">WP_900000002.1:43:rpsL_K43T|1|1|rpsL|rpsL|mutation|2|||rpsL_mut\n{rps}\n"
    f">WP_900000003.1:43:rpsL_K43T|1|1|rpsL|rpsL|mutation|2|||rpsL_mut\n{rps}\n")
(la / "AMRProt-mutation.tsv").write_text(
    "#taxgroup\taccession_version\tmutation_position\tstandard_mutation_symbol\t"
    "reported_mutation_symbol\tclass\tsubclass\tmutated_protein_name\n"
    "Klebsiella_pneumoniae\tWP_900000002.1\t43\trpsL_K43T\trpsL_K43T\tAMINOGLYCOSIDE\tSTREPTOMYCIN\tRpsL\n"
    "Klebsiella_pneumoniae\tWP_900000002.1\t88\trpsL_K88R\trpsL_K88R\tAMINOGLYCOSIDE\tSTREPTOMYCIN\tRpsL\n"
    "Escherichia\tWP_900000003.1\t43\trpsL_K43T\trpsL_K43T\tAMINOGLYCOSIDE\tSTREPTOMYCIN\tRpsL\n")
(lp / "rpsL.fsa").write_text(">rpsL\nAGGAGCTATTTA" + "".join(CODON[x] for x in rps) + "TAA\n")
(lp / "resistens-overview.txt").write_text(
    "#Gene_ID\tGene_name\tCodon_pos\tRef_nuc\tRef_codon\tRes_codon\tResistance\tPMID\tMechanism\t"
    "Notes\tRequired_mut\n"
    "rpsL\trpsL\t43\tAAG\tK\tT\tStreptomycin\t1\t\t\t\n"
    "rpsL\trpsL\t88\tAAG\tK\tR\tStreptomycin\t1\t\t\t\n")
# second PointFinder gene: 2-codon leader, but its entry uses the file numbering (file codon 32 =
# residue 30 of the CDS), as the tool does -> informational, not a defect
gyb = list("M" + "".join(rng.choice(AA) for _ in range(59)))
gyb[29] = "E"
gyb = "".join(gyb)
(lp / "gyrB.fsa").write_text(">gyrB\nAGTAAA" + "".join(CODON[x] for x in gyb) + "TAA\n")
with open(lp / "resistens-overview.txt", "a") as fh:
    fh.write("gyrB\tgyrB\t32\tGAA\tE\tK\tTestomycin\t1\t\t\t\n")
# a per-gene file that holds another gene (the PointFinder ethA-promoter-size-74bp.fsa situation)
(lp / "abcB.fsa").write_text(">xyzC_1_AB000001.1\n" + "".join(CODON[x] for x in gyb) + "TAA\n")
with open(lp / "resistens-overview.txt", "a") as fh:
    fh.write("abcB\tabcB\t10\tGAA\tE\tK\tTestomycin\t1\t\t\t\n")
run(L / "out", amrfinder=la, pointfinder=L / "pointfinder")
lrows = list(csv.DictReader(open(L / "out" / "mutations.tsv", newline=""), delimiter="\t"))
for r in (x for x in lrows if x["db"] == "pointfinder" and x["gene_key"] == "rpsl"):
    if r["ref_check"] == "ok":
        fail.append(f"leader: file codon {r['pos']} should not check out ({r['ref_check']})")
    if r["numbering"] != "cds_leader:+4":
        fail.append(f"leader: numbering of {r['symbol']} is '{r['numbering']}', not cds_leader:+4")
    if r["lift_check"] != "same_ref" or r["lifted_pos"] != r["pos"]:
        fail.append(f"leader: {r['symbol']} lifted to {r['lifted_pos']} ({r['lift_check']})")
lseen = defaultdict(set)
for r in lrows:
    lseen[(r["lifted_pos"], r["ref"], r["alt"])].add(r["db"])
if {k for k, v in lseen.items() if len(v) == 2} != {("43", "K", "T"), ("88", "K", "R")}:
    fail.append(f"leader: shared changes {dict(lseen)}")

# --- E. coli-numbered duplicate in an rRNA list (the AMRFinderPlus S. aureus 23S situation) ----
# 'S. aureus' 23S = 20 extra bases + the 'E. coli' 23S, so own = E. coli + 20. Entries: T220A
# (= E. coli T200A, correct) and T201A (the E. coli number + 1: same base by construction, so it
# passes the own check). Expected: T201A flagged as a possible duplicate of T220A, T220A not.
NT = "ACGT"
eco23 = list("".join(rng.choice(NT) for _ in range(400)))
eco23[199] = eco23[180] = eco23[179] = "T"
eco23 = "".join(eco23)
sau23 = "".join(rng.choice(NT) for _ in range(20)) + eco23
D = Path(tempfile.mkdtemp())
da = D / "amrfinder"
da.mkdir()
hdr = ("#accession_version@gene_name@gene_symbol:start-stop\tmutation_position\tstandard_mutation_symbol\t"
       "reported_mutation_symbol\tclass\tsubclass\tmutated_gene_name\n")
eid, sid = "NC_900001.1@23S_ribosomal_RNA@23S:1-400", "NC_900002.1@23S_ribosomal_RNA@23S:1-420"
(da / "AMR_DNA-Escherichia.tsv").write_text(hdr + f"{eid}\t200\t23S_T200A\t23S_T200A\tX\tX\t23S\n")
(da / "AMR_DNA-Escherichia.fa").write_text(f">{eid}\n{eco23}\n")
# T200G: E. coli-numbered too, but its change (T->G) is not listed at the native position 220,
# so it has no same-change twin; its number is exactly T220A's E. coli number -> the other type
(da / "AMR_DNA-Staphylococcus_aureus.tsv").write_text(
    hdr + f"{sid}\t220\t23S_T220A\t23S_T220A\tX\tX\t23S\n{sid}\t201\t23S_T201A\t23S_T201A\tX\tX\t23S\n"
        + f"{sid}\t200\t23S_T200G\t23S_T200G\tX\tX\t23S\n")
(da / "AMR_DNA-Staphylococcus_aureus.fa").write_text(f">{sid}\n{sau23}\n")
run(D / "out", amrfinder=da)
drows = {r["symbol"]: r for r in csv.DictReader(open(D / "out" / "mutations.tsv", newline=""),
                                                  delimiter="\t")}
if "possible_ecoli_numbered_duplicate_of:23S_T220A" not in drows.get("23S_T201A", {}).get("issues", ""):
    fail.append(f"duplicate: T201A not flagged ({drows.get('23S_T201A', {}).get('issues')!r})")
if drows.get("23S_T220A", {}).get("issues"):
    fail.append(f"duplicate: T220A flagged ({drows['23S_T220A']['issues']!r})")
if "possible_ecoli_numbered_entry_at_site_of:23S_T220A" not in drows.get("23S_T200G", {}).get("issues", ""):
    fail.append(f"duplicate: T200G not flagged ({drows.get('23S_T200G', {}).get('issues')!r})")

# --- protein near-pair (the M. tuberculosis GyrA D89N / D94N situation) -----------------------
# 'Mycobacterium' GyrA = 7 extra residues + the E. coli-like protein, so own = E. coli + 7; entries
# D94N (= E. coli D87N) and D89N (a real neighbouring Asp). Expected: not flagged (protein), but
# listed for review.
mprot = list("M" + "".join(rng.choice(AA) for _ in range(6)) + prot)
mprot[88] = "D"                                   # own residue 89
mprot[86] = mprot[94] = "E"                       # own residues 87 and 95
mprot = "".join(mprot)
P2 = Path(tempfile.mkdtemp())
(P2 / "amrfinder").mkdir()
(P2 / "amrfinder" / "AMRProt.fa").write_text(
    f">WP_900000001.1:83:gyrA_S83L|1|1|gyrA|gyrA|mutation|2|||gyrA_mut\n{prot}\n"
    f">WP_900000004.1:94:gyrA_D94N|1|1|gyrA|gyrA|mutation|2|||gyrA_mut\n{mprot}\n")
(P2 / "amrfinder" / "AMRProt-mutation.tsv").write_text(
    "#taxgroup\taccession_version\tmutation_position\tstandard_mutation_symbol\t"
    "reported_mutation_symbol\tclass\tsubclass\tmutated_protein_name\n"
    "Escherichia\tWP_900000001.1\t87\tgyrA_D87N\tgyrA_D87N\tQ\tQ\tGyrA\n"
    "Mycobacterium\tWP_900000004.1\t94\tgyrA_D94N\tgyrA_D94N\tQ\tQ\tGyrA\n"
    "Mycobacterium\tWP_900000004.1\t89\tgyrA_D89N\tgyrA_D89N\tQ\tQ\tGyrA\n")
run(P2 / "out", amrfinder=P2 / "amrfinder")
prows = list(csv.DictReader(open(P2 / "out" / "mutations.tsv", newline=""), delimiter="\t"))
if any(r["issues"] for r in prows):
    fail.append(f"protein near-pair flagged: {[(r['symbol'], r['issues']) for r in prows if r['issues']]}")
# a protein entry at the exact E. coli number of another entry with a DIFFERENT change is not
# listed: on 20 residues such a pair is more likely two real neighbouring mutations
# ... and a nearer entry with another change must not hide it: E87K sits exactly on D94N's
# E. coli number (distance 0, different change), while its own same-change partner E95K is one
# residue away (distance 1). E87K must still be listed, paired with E95K.
with open(P2 / "amrfinder" / "AMRProt-mutation.tsv", "a") as fh:
    fh.write("Mycobacterium\tWP_900000004.1\t87\tgyrA_E87K\tgyrA_E87K\tQ\tQ\tGyrA\n"
             "Mycobacterium\tWP_900000004.1\t95\tgyrA_E95K\tgyrA_E95K\tQ\tQ\tGyrA\n")
run(P2 / "out", amrfinder=P2 / "amrfinder")
rev = json.loads((P2 / "out" / "info.json").read_text()).get("_duplicate_review", [])
if sorted((x["entry"], x["near"]) for x in rev) != [("gyrA_D89N", "gyrA_D94N"), ("gyrA_E87K", "gyrA_E95K")]:
    fail.append(f"protein near-pair not listed for review: {rev}")

# --- reference already carries the alternative (the CARD ARO:3004836 / ARO:3004163 situation) --
# CARD protein model with W at 30 and an entry R30W; PointFinder gene whose codon 40 is TGG (W)
# and an entry R40W. Expected: ref_check 'alt_in_ref' in both databases.
aw = list("M" + "".join(rng.choice(AA.replace("W", "")) for _ in range(79)))
aw[29], aw[39] = "W", "W"
aw = "".join(aw)
A2 = Path(tempfile.mkdtemp())
(A2 / "card").mkdir()
(A2 / "pointfinder" / "helicobacter_pylori").mkdir(parents=True)
(A2 / "card" / "card.json").write_text(json.dumps({"_version": "9.9.9", "3": {
    "model_type": "protein variant model", "ARO_accession": "9000003",
    "model_name": "Helicobacter pylori abcA conferring resistance to testomycin",
    "model_sequences": {"sequence": {"1": {"protein_sequence": {"sequence": aw},
                                           "NCBI_taxonomy": {"NCBI_taxonomy_name": "Helicobacter pylori"}}}},
    "model_param": {"snp": {"param_type": "single resistance variant", "param_value": {"1": "R30W"}}}}}))
(A2 / "pointfinder" / "helicobacter_pylori" / "abcA.fsa").write_text(
    ">abcA\n" + "".join(CODON[x] for x in aw) + "TAA\n")
(A2 / "pointfinder" / "helicobacter_pylori" / "resistens-overview.txt").write_text(
    "#Gene_ID\tGene_name\tCodon_pos\tRef_nuc\tRef_codon\tRes_codon\tResistance\tPMID\tMechanism\t"
    "Notes\tRequired_mut\n"
    "abcA\tabcA\t40\tCGT\tR\tW\tTestomycin\t1\t\t\t\n")
run(A2 / "out", card=A2 / "card", pointfinder=A2 / "pointfinder")
for r in csv.DictReader(open(A2 / "out" / "mutations.tsv", newline=""), delimiter="\t"):
    if r["ref_check"] != "alt_in_ref":
        fail.append(f"alt_in_ref: {r['db']} {r['symbol']} ref_check={r['ref_check']}")

# --- rRNA stored on the wrong strand (AMRFinderPlus S. pneumoniae 23S, CARD ARO:3004170) -------
# 'E. coli' 23S as anchor; a 'Streptococcus' 23S (~10 % divergent) stored reverse-complemented,
# with three entries whose positions fit the stored (wrong) strand. The entries must not decide
# the strand: the alignment to E. coli turns the record, and the rows are flagged. A CARD model
# labelled '-' whose sequence is already gene-oriented (so the label turns it the wrong way) is
# flagged as a label contradiction.
def mutate(sq, frac):
    sq = list(sq)
    for i in rng.sample(range(len(sq)), int(frac * len(sq))):
        sq[i] = rng.choice(NT.replace(sq[i], ""))
    return "".join(sq)
def rcomp(sq):
    return sq[::-1].translate(str.maketrans("ACGT", "TGCA"))
spn = mutate(eco23, 0.10)
stored = rcomp(spn)
S2 = Path(tempfile.mkdtemp())
sa, sc = S2 / "amrfinder", S2 / "card"
sa.mkdir()
sc.mkdir()
spid = "NC_900003.1@23S_ribosomal_RNA@23S:1-400"
(sa / "AMR_DNA-Escherichia.tsv").write_text(hdr + f"{eid}\t200\t23S_T200A\t23S_T200A\tX\tX\t23S\n")
(sa / "AMR_DNA-Escherichia.fa").write_text(f">{eid}\n{eco23}\n")
lines = "".join(f"{spid}\t{p_}\t23S_{stored[p_ - 1]}{p_}{'A' if stored[p_ - 1] != 'A' else 'C'}\t"
                f"x\tX\tX\t23S\n" for p_ in (100, 150, 300))
(sa / "AMR_DNA-Streptococcus_pneumoniae.tsv").write_text(hdr + lines)
(sa / "AMR_DNA-Streptococcus_pneumoniae.fa").write_text(f">{spid}\n{stored}\n")
(sc / "card.json").write_text(json.dumps({"_version": "9.9.9", "4": {
    "model_type": "rRNA gene variant model", "ARO_accession": "9000004",
    "model_name": "Streptococcus pneumoniae 23S rRNA with mutation conferring resistance to testomycin",
    "model_sequences": {"sequence": {"1": {
        "dna_sequence": {"sequence": mutate(eco23, 0.10), "strand": "-"},
        "NCBI_taxonomy": {"NCBI_taxonomy_name": "Streptococcus pneumoniae"}}}},
    "model_param": {"snp": {"param_type": "single resistance variant", "param_value": {"1": "a10g"}}}}}))
run(S2 / "out", amrfinder=sa, card=sc)
srows = list(csv.DictReader(open(S2 / "out" / "mutations.tsv", newline=""), delimiter="\t"))
for r in srows:
    want = {"amrfinder": "stored_reverse_complement", "card": "strand_label_contradicts_sequence"}.get(r["db"])
    if r["genus"] == "Streptococcus" and want not in r["issues"]:
        fail.append(f"strand: {r['db']} {r['symbol']} issues={r['issues']!r}")
    if r["genus"] == "Escherichia" and r["issues"]:
        fail.append(f"strand: E. coli flagged {r['issues']!r}")

# --- genus and species level (the Campylobacter situation) ------------------------------------
# One GyrA-like protein and the change T86I in AMRFinderPlus (taxgroup 'Campylobacter', genus
# only), PointFinder (directory 'campylobacter') and CARD ('Campylobacter coli'). Expected: the
# change is shared by all three at genus level and at species level, where C. jejuni and C. coli
# are pooled (the genus-only labels map to C. jejuni, CARD names C. coli).
cj = list("M" + "".join(rng.choice(AA) for _ in range(149)))
cj[85] = "T"
cj = "".join(cj)
G2 = Path(tempfile.mkdtemp())
ga, gc, gp = G2 / "amrfinder", G2 / "card", G2 / "pointfinder" / "campylobacter"
for d_ in (ga, gc, gp):
    d_.mkdir(parents=True)
(ga / "AMRProt.fa").write_text(f">WP_900000005.1:86:gyrA_T86I|1|1|gyrA|gyrA|mutation|2|||gyrA_mut\n{cj}\n")
(ga / "AMRProt-mutation.tsv").write_text(
    "#taxgroup\taccession_version\tmutation_position\tstandard_mutation_symbol\t"
    "reported_mutation_symbol\tclass\tsubclass\tmutated_protein_name\n"
    "Campylobacter\tWP_900000005.1\t86\tgyrA_T86I\tgyrA_T86I\tQ\tQ\tGyrA\n")
(gc / "card.json").write_text(json.dumps({"_version": "9.9.9", "5": {
    "model_type": "protein variant model", "ARO_accession": "9000005",
    "model_name": "Campylobacter coli gyrA conferring resistance to fluoroquinolones",
    "model_sequences": {"sequence": {"1": {"protein_sequence": {"sequence": cj},
                                           "NCBI_taxonomy": {"NCBI_taxonomy_name": "Campylobacter coli"}}}},
    "model_param": {"snp": {"param_type": "single resistance variant", "param_value": {"1": "T86I"}}}}}))
(gp / "gyrA.fsa").write_text(">gyrA\n" + "".join(CODON[x] for x in cj) + "TAA\n")
(gp / "resistens-overview.txt").write_text(
    "#Gene_ID\tGene_name\tCodon_pos\tRef_nuc\tRef_codon\tRes_codon\tResistance\tPMID\tMechanism\t"
    "Notes\tRequired_mut\n"
    "gyrA\tgyrA\t86\tACC\tT\tI\tCiprofloxacin\t1\t\t\t\n")
run(G2 / "out", amrfinder=ga, card=gc, pointfinder=G2 / "pointfinder")
lv = json.loads((G2 / "out" / "info.json").read_text())["_species"]["levels"]
three = "amrfinder+card+pointfinder"
got = {k: lv[k][0].get(three, 0) for k in ("genus", "species")}
if got != {"genus": 1, "species": 1}:
    fail.append(f"species levels: three-way changes {got}")
grows = list(csv.DictReader(open(G2 / "out" / "mutations.tsv", newline=""), delimiter="\t"))
from argeement.mutations import load_species_aliases, species_of  # noqa: E402
_al = load_species_aliases()
for lab, want in (("Klebsiella mutant", "Klebsiella pneumoniae"),
                  ("Pseudomonas mutant", "Pseudomonas aeruginosa"),
                  ("Salmonella isangi", "Salmonella enterica"), ("Salmonella serovars", "Salmonella enterica"),
                  ("Salmonella enterica subsp. enterica serovar Typhimurium", "Salmonella enterica"),
                  ("Salmonella bongori", "Salmonella bongori"), ("salmonella", "Salmonella enterica"),
                  ("Neisseria meningititis", "Neisseria meningitidis"),
                  ("Klebsiella_pneumoniae", "Klebsiella pneumoniae")):
    if species_of(lab, _al, False) != want:
        fail.append(f"species_of({lab!r}) = {species_of(lab, _al, False)!r}, not {want!r}")
if {r["species"] for r in grows} != {"Campylobacter jejuni/coli"}:
    fail.append(f"species column: {sorted({r['species'] for r in grows})}")

# --- ambiguous offset (the CARD Helicobacter 16S situation, on a protein) --------------------
# Sites W50, W60, W70; the sequence has W only at 55, 65, 75 and 60, 70, 80, so the offsets +5
# and +10 both fit all three sites on different residues. Expected: numbering 'ambiguous:...',
# entries not lifted (lift_check ambiguous_numbering, empty lifted_pos).
amb = [rng.choice(AA.replace("W", "")) for _ in range(120)]
for i in (55, 65, 75, 60, 70, 80):
    amb[i - 1] = "W"
amb = "".join(amb)
C2 = Path(tempfile.mkdtemp())
(C2 / "card").mkdir()
(C2 / "card" / "card.json").write_text(json.dumps({"_version": "9.9.9", "2": {
    "model_type": "protein variant model", "ARO_accession": "9000002",
    "model_name": "Helicobacter pylori xyzA conferring resistance to testomycin",
    "model_sequences": {"sequence": {"1": {"protein_sequence": {"sequence": amb},
                                           "NCBI_taxonomy": {"NCBI_taxonomy_name": "Helicobacter pylori"}}}},
    "model_param": {"snp": {"param_type": "single resistance variant",
                            "param_value": {"1": "W50R", "2": "W60R", "3": "W70R"}}}}}))
run(C2 / "out", card=C2 / "card")
arows = list(csv.DictReader(open(C2 / "out" / "mutations.tsv", newline=""), delimiter="\t"))
for r in arows:
    if not r["numbering"].startswith("ambiguous:") or r["lift_check"] != "ambiguous_numbering" \
            or r["lifted_pos"]:
        fail.append(f"ambiguous: {r['symbol']} numbering={r['numbering']} lift={r['lift_check']} "
                    f"pos={r['lifted_pos']}")

# --- relational tables: present, consistent, and every issue type turns up where expected ----
def issue_types(d):
    return {r["type"] for r in csv.DictReader(open(d / "mutation_issues.tsv", newline=""), delimiter="\t")}
# a file that starts before the start codon but whose entries use the file numbering: informational
lead_types = {r["id"]: r["type"] for r in csv.DictReader(open(L / "out" / "mutation_issues.tsv", newline=""),
                                                         delimiter="\t") if r["scope"] == "reference"}
lref = {r["ref_key"] for r in csv.DictReader(open(L / "out" / "mutation_references.tsv", newline=""),
                                               delimiter="\t")}
wrong = [r for r in csv.DictReader(open(L / "out" / "mutation_issues.tsv", newline=""), delimiter="\t")
         if r["type"] == "file_holds_other_gene"]
if not wrong or any(r["scope"] != "reference" or r["id"] not in lref for r in wrong):
    fail.append(f"file_holds_other_gene: {wrong}")
if lead_types.get("pointfinder:klebsiella/rpsL") != "cds_leader" or \
        lead_types.get("pointfinder:klebsiella/gyrB") != "file_starts_before_start_codon":
    fail.append(f"leader issue type: {lead_types}")
for d_, want in ((L / "out", "cds_leader"), (D / "out", "possible_ecoli_numbered_duplicate_of"),
                 (P2 / "out", "review_near_ecoli_number"), (A2 / "out", "alt_in_ref"),
                 (S2 / "out", "stored_reverse_complement"), (S2 / "out", "strand_label_contradicts_sequence"),
                 (C2 / "out", "ambiguous_numbering")):
    if want not in issue_types(d_):
        fail.append(f"mutation_issues of {d_.parent.name}: no {want} ({sorted(issue_types(d_))})")
ent = list(csv.DictReader(open(out / "mutation_entries.tsv", newline=""), delimiter="\t"))
refs_t = {r["ref_key"]: r for r in csv.DictReader(open(out / "mutation_references.tsv", newline=""),
                                                    delimiter="\t")}
sites_t = {r["site_id"]: r for r in csv.DictReader(open(out / "mutation_sites.tsv", newline=""),
                                                     delimiter="\t")}
if len(ent) != len(rows) or any(e["ref_key"] not in refs_t for e in ent):
    fail.append("mutation_entries: rows or reference keys do not match")
if sum(int(r["entries"]) for r in refs_t.values()) != len(ent):
    fail.append("mutation_references: entry counts do not add up")
for e in ent:
    for f_ in ("genus_site", "species_site"):
        if e[f_] and e[f_] not in sites_t:
            fail.append(f"mutation_entries: {f_} {e[f_]} not in mutation_sites")
if {sites_t[e["genus_site"]]["databases"] for e in ent if e["genus_site"]} != {"amrfinder+card+pointfinder"}:
    fail.append(f"mutation_sites: {sorted(v['databases'] for v in sites_t.values())}")

# --- public tables: normalised, keys and correspondences only ---------------------------------
from argeement.mutations import PUBLIC_TABLES, mut_id, public_tables  # noqa: E402


def pub_rows(d, n):
    return list(csv.DictReader(open(d / f"{n}.tsv", newline=""), delimiter="\t"))


for src in (out, L / "out", D / "out", P2 / "out", S2 / "out"):
    pub = src.parent / "public"
    public_tables(src, pub)
    full = list(csv.DictReader(open(src / "mutation_entries.tsv", newline=""), delimiter="\t"))
    t = {n: pub_rows(pub, n) for n in PUBLIC_TABLES}
    for n, cols in PUBLIC_TABLES.items():
        if t[n] and list(t[n][0]) != cols:
            fail.append(f"public {n}: columns {list(t[n][0])}")
    # no notation of any entry leaks out (hash columns excluded: hex symbols can occur by chance)
    text = "".join("\t".join(v for k, v in r.items() if k not in ("mut_id", "change_key")) + "\n"
                   for n in PUBLIC_TABLES for r in t[n])
    for e in full:
        if e["symbol"] and e["symbol"] in text:
            fail.append(f"public tables of {src.parent.name} contain the symbol {e['symbol']}")
            break
    # keys: unique, complete, and every reference resolves
    me = {r["meid"]: r for r in t["mut_entries"]}
    if len(me) != len(t["mut_entries"]) or {r["mut_id"] for r in me.values()} != {e["mut_id"] for e in full}:
        fail.append(f"public mut_entries of {src.parent.name}: keys")
    refs_ = {r["ref_id"] for r in t["mut_references"]}
    sites_ = {r["site_id"] for r in t["mut_sites"]}
    ch_ = {r["change_id"]: r for r in t["mut_changes"]}
    bad = [r for r in t["mut_entries"] if r["ref_id"] not in refs_] + \
          [r for r in t["mut_changes"] if r["site_id"] not in sites_] + \
          [r for r in t["mut_entry_changes"] if r["meid"] not in me or r["change_id"] not in ch_] + \
          [r for r in t["mut_issues"] if (r["meid"] and r["meid"] not in me) or
           (r["related_meid"] and r["related_meid"] not in me) or (r["ref_id"] and r["ref_id"] not in refs_)] + \
          [r for r in t["mut_references"] if (r["anchor_ref_id"] and r["anchor_ref_id"] not in refs_)]
    if bad:
        fail.append(f"public tables of {src.parent.name}: unresolved keys {bad[:2]}")
# the tables load into SQLite with the export's schema, foreign keys on, whatever the row order
# (self-references of mut_references: an anchor may come after the references that use it)
import sqlite3  # noqa: E402
from argeement.export import MUT_SCHEMA  # noqa: E402
for src in (out, S2 / "out"):
    pub = src.parent / "public"
    con = sqlite3.connect(":memory:")
    con.executescript("CREATE TABLE databases (db_id INTEGER PRIMARY KEY, db TEXT);" + MUT_SCHEMA)
    con.executemany("INSERT INTO databases VALUES (?, ?)", [(1, "amrfinder"), (2, "card"), (3, "pointfinder")])
    con.commit()                               # PRAGMA foreign_keys has no effect inside a transaction
    con.execute("PRAGMA foreign_keys = ON")
    if con.execute("PRAGMA foreign_keys").fetchone()[0] != 1:
        fail.append("SQLite: foreign keys could not be switched on")
    try:
        with con:
            for n, cols in PUBLIC_TABLES.items():
                rs = pub_rows(pub, n)
                if n == "mut_references":
                    rs = rs[::-1]
                con.executemany(f"INSERT INTO {n} ({','.join(cols)}) VALUES ({','.join('?' * len(cols))})",
                                [[None if r[c] == "" else r[c] for c in cols] for r in rs])
        if con.execute("PRAGMA foreign_key_check").fetchall():
            fail.append(f"SQLite load of {src.parent.name}: foreign key violations")
    except sqlite3.IntegrityError as exc:
        fail.append(f"SQLite load of {src.parent.name}: {exc}")

# the same change in three databases: one distinct mutation per level, linked to three entries
t = {n: pub_rows(T / "public", n) for n in PUBLIC_TABLES}
site_level = {r["site_id"]: r["level"] for r in t["mut_sites"]}
genus3 = [c for c in t["mut_changes"] if site_level[c["site_id"]] == "genus" and c["n_databases"] == "3"]
links = Counter(r["change_id"] for r in t["mut_entry_changes"])
if len(genus3) != 2 or any(links[c["change_id"]] != 3 for c in genus3):
    fail.append(f"public mut_changes: {genus3}, links {dict(links)}")
if any(r["mut_id"] != mut_id(r) for r in rows):
    fail.append("mut_id not reproducible from the row")
# a duplicate issue points to the entry it seems to copy
dt = {n: pub_rows(D / "public", n) for n in PUBLIC_TABLES}
by_meid = {r["meid"]: r["mut_id"] for r in dt["mut_entries"]}
want_rel = {r["symbol"]: r["mut_id"] for r in csv.DictReader(open(D / "out" / "mutations.tsv", newline=""),
                                                              delimiter="\t")}
dup = [x for x in dt["mut_issues"] if x["type"] == "possible_ecoli_numbered_duplicate_of"]
if [(by_meid[x["meid"]], by_meid[x["related_meid"]]) for x in dup] != [(want_rel["23S_T201A"], want_rel["23S_T220A"])]:
    fail.append(f"public duplicate issue: {dup}")
# repeated listings of one entry are merged: one row per mut_id
if len({r["mut_id"] for r in t["mut_entries"]}) != len(t["mut_entries"]):
    fail.append("public mut_entries: repeated mut_id")

if b"\r\n" in (out / "mutations.tsv").read_bytes():
    fail.append("mutations.tsv has CRLF line endings")

# determinism: the outputs must not depend on the hash seed (set order)
root = Path(__file__).resolve().parents[1]
for seed in ("1", "2"):
    subprocess.run([sys.executable, "-m", "argeement", "mutations", "--amrfinder", str(a), "--card", str(c),
                    "--pointfinder", str(T / "pointfinder"), "--out", str(T / f"seed{seed}")],
                   cwd=root, env={**os.environ, "PYTHONHASHSEED": seed}, check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
for f in ("mutations.tsv", "ref_pairs.tsv", "summary.md", "info.json", "counts.json",
          "mutation_references.tsv", "mutation_entries.tsv", "mutation_sites.tsv", "mutation_issues.tsv"):
    if (T / "seed1" / f).read_bytes() != (T / "seed2" / f).read_bytes():
        fail.append(f"{f} depends on the hash seed")

if fail:
    print("FAIL test_mutations\n  " + "\n  ".join(fail))
    sys.exit(1)
print("OK test_mutations")
