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
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from argeement.mutations import run  # noqa: E402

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

if b"\r\n" in (out / "mutations.tsv").read_bytes():
    fail.append("mutations.tsv has CRLF line endings")

# determinism: the outputs must not depend on the hash seed (set order)
root = Path(__file__).resolve().parents[1]
for seed in ("1", "2"):
    subprocess.run([sys.executable, "-m", "argeement", "mutations", "--amrfinder", str(a), "--card", str(c),
                    "--pointfinder", str(T / "pointfinder"), "--out", str(T / f"seed{seed}")],
                   cwd=root, env={**os.environ, "PYTHONHASHSEED": seed}, check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
for f in ("mutations.tsv", "ref_pairs.tsv", "summary.md", "info.json", "counts.json"):
    if (T / "seed1" / f).read_bytes() != (T / "seed2" / f).read_bytes():
        fail.append(f"{f} depends on the hash seed")

if fail:
    print("FAIL test_mutations\n  " + "\n  ".join(fail))
    sys.exit(1)
print("OK test_mutations")
