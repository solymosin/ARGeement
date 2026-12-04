#!/usr/bin/env bash
# Test of the whole Snakemake chain from local sources, with two profiles, without downloads:
# pinned profile (local directories + git ref), rerun without changes,
# a second profile, diff between profiles, and the version check.
set -euo pipefail
# the caller's settings (e.g. FORCE=1 ./server_release.sh) must not reach the tested runs:
# with FORCE inherited, the rerun in step 2 would build again instead of stopping
unset FORCE CHECK_ONLY
SRC="$(cd "$(dirname "$0")/.." && pwd)"
T=$(mktemp -d)
# copy the code only: on a build server the directory also holds work/, releases/ and local data
mkdir -p "$T/proj"
tar -C "$SRC" -cf - --exclude=./work --exclude=./releases --exclude=./.snakemake --exclude=./logs \
    --exclude=./manuscript --exclude=./docs --exclude=./saliva_dbs --exclude=./concordance/genomes \
    --exclude=./concordance/calls --exclude=./concordance/db --exclude='*/__pycache__' --exclude=./.git . \
    | tar -C "$T/proj" -xf -
cd "$T/proj"
python3 tests/make_test_data.py "$T/v1" > /dev/null
python3 tests/make_test_data.py "$T/v2" --v2 > /dev/null

# ResFinder as a git repository with two commits: the ref must select the older one
R="$T/resfinder_git"; mkdir -p "$R"
cp "$T"/v1/resfinder/*.fsa "$R"/ && echo "2.4.0" > "$R/VERSION"
git -C "$R" init -q && git -C "$R" add -A && git -C "$R" -c user.name=t -c user.email=t@t commit -qm v1
OLD=$(git -C "$R" rev-parse --short HEAD)
cp "$T"/v2/resfinder/*.fsa "$R"/ && echo "2.5.0" > "$R/VERSION"
git -C "$R" add -A && git -C "$R" -c user.name=t -c user.email=t@t commit -qm v2

cat > "$T/pinned.yaml" << YAML
profile: pinned
mmseqs: $(command -v mmseqs)
databases:
  card: {local: $T/v1/card, expect_version: "4.0.1"}
  amrfinder: {local: $T/v1/amrfinder, expect_version: "2026-08-15.1"}
  resfinder: {url: $R, ref: "$OLD", expect_version: "$OLD"}
  pointfinder: {local: $T/v1/pointfinder, expect_version: "4.1.1"}
  disinfinder: {local: $T/v1/disinfinder, expect_version: "09fc831"}
YAML
cat > "$T/newer.yaml" << YAML
profile: newer
mmseqs: $(command -v mmseqs)
databases:
  card: {local: $T/v2/card}
  amrfinder: {local: $T/v2/amrfinder}
  resfinder: {local: $T/v2/resfinder}
  pointfinder: {enabled: false}
  disinfinder: {enabled: false}
YAML

echo "== 1. pinned profile"
THREADS=2 ./update.sh "$T/pinned.yaml" > "$T/log1" 2>&1 || { cat "$T/log1"; exit 1; }
test -f releases/pinned/latest/manifest.json
grep -q '"profile": "pinned"' releases/pinned/latest/manifest.json
grep -q "2.4.0 (git $OLD)" releases/pinned/latest/manifest.json
test -f releases/pinned/latest/config.yaml
test -f releases/pinned/latest/inventory_pointfinder.json
test -f releases/pinned/latest/mutations/mutations.tsv          # mutation module (step 1)
grep -q '"mutations"' releases/pinned/latest/manifest.json
# the public export carries the point-mutation correspondence tables, in the same schema
E=releases/pinned/latest/export
for f in mut_references mut_sites mut_changes mut_entries mut_entry_changes mut_issues; do
    test -f $E/$f.tsv
    grep -q "  $f.tsv\$" $E/SHA256SUMS
done
test -f $E/mut_species_aliases.yaml
(cd $E && sha256sum --quiet -c SHA256SUMS)
grep -q 'mut_changes' $E/README.md
# every Python block of the README runs in the export directory (brace bugs, missing files)
python3 - "$E" <<'PYEOF'
import re, subprocess, sys
d = sys.argv[1]
blocks = re.findall(r"```python\n(.*?)```", open(f"{d}/README.md").read(), re.S)
assert len(blocks) >= 3, f"README: {len(blocks)} python blocks"
for i, b in enumerate(blocks, 1):
    r = subprocess.run([sys.executable, "-c", b], cwd=d, capture_output=True, text=True)
    assert r.returncode == 0, f"README block {i} failed:\n{r.stderr[-600:]}"
PYEOF
# the manifest says how many rows the exported tables have, not only the local ones
python3 - "$E" <<'PYEOF'
import csv, json, sys
d = sys.argv[1]
m = json.load(open(f"{d}/manifest.json"))["mutations"]
assert "tables_scope" in m, "manifest: no tables_scope"
for t, n in m["export_tables"].items():
    rows = sum(1 for _ in open(f"{d}/{t}.tsv")) - 1
    assert rows == n, f"manifest export_tables {t}: {n} vs {rows} rows"
PYEOF
grep -q 'CREATE TABLE mut_changes' $E/schema.sql
test "$(head -1 $E/mut_entries.tsv)" = "$(printf 'meid\tdb_id\tmut_id\tref_id\tkind')"
# the whole export loads into SQLite with every foreign key resolved (the README example)
(cd $E && python3 - <<'PYEOF'
import os, sqlite3, pandas as pd
con = sqlite3.connect(":memory:")
con.executescript(open("schema.sql").read())
con.execute("PRAGMA foreign_keys = ON")
for t in ["databases", "relation_types", "families", "proteins", "entries", "relations",
          "mut_references", "mut_sites", "mut_changes", "mut_entries", "mut_entry_changes", "mut_issues"]:
    pd.read_csv(f"{t}.tsv", sep="\t", keep_default_na=False, na_values=[""]).to_sql(t, con, if_exists="append", index=False)
assert not con.execute("PRAGMA foreign_key_check").fetchall(), "foreign key violation"
n = con.execute("SELECT count(*) FROM mut_entries").fetchone()[0]
assert n > 0 and con.execute("SELECT count(*) FROM databases WHERE db = 'pointfinder'").fetchone()[0] == 1
PYEOF
)
grep -q "PointFinder" releases/pinned/latest/DATABASES.md
grep -q "1 AMR_DNA-\* files" releases/pinned/latest/DATABASES.md          # copied from the local source
grep -q '"disinfinder": "2.0.1 (git 09fc831)"' releases/pinned/latest/manifest.json
test ! -f releases/newer/latest/inventory_pointfinder.json 2>/dev/null || true
python3 - releases/pinned/latest/config.yaml << 'PY'
import sys, yaml
c = yaml.safe_load(open(sys.argv[1]))
# the profile overrides, but the rest of the base configuration is kept
assert c["profile"] == "pinned"
assert c["params"]["same_family_pident"] == 90.0, "params lost"
assert "AMR-SUSCEPTIBLE" in c["amrfinder"]["exclude_subtypes"], "amrfinder filters lost"
assert c["databases"]["card"]["url"].startswith("https://"), "card.url lost (non-recursive merge)"
assert c["databases"]["card"]["local"].endswith("/v1/card")
PY

echo "== 2. rerun without changes"
sleep 1
THREADS=2 ./update.sh "$T/pinned.yaml" 2>&1 | grep -q "No new database version"
test "$(ls releases/pinned | grep -vc latest)" -eq 1

echo "== 2b. version check only (CHECK_ONLY)"
rc=0; CHECK_ONLY=1 THREADS=2 ./update.sh "$T/pinned.yaml" > "$T/log2b" 2>&1 || rc=$?
{ test $rc -eq 0 && grep -q "No new database version" "$T/log2b"; } || { cat "$T/log2b"; exit 1; }
rc=0; CHECK_ONLY=1 THREADS=2 ./update.sh "$T/newer.yaml" > "$T/log2c" 2>&1 || rc=$?
test $rc -eq 10 || { cat "$T/log2c"; exit 1; }
test "$(ls releases/pinned | grep -vc latest)" -eq 1
test -z "$(ls releases/newer 2>/dev/null)"

echo "== 3. second profile with its own release series"
THREADS=2 ./update.sh "$T/newer.yaml" > "$T/log3" 2>&1 || { cat "$T/log3"; exit 1; }
test -f releases/newer/latest/manifest.json
if grep -q '"disinfinder"' releases/newer/latest/manifest.json; then echo "ERROR: disabled DisinFinder in the release"; exit 1; fi
test "$(readlink releases/pinned/latest)" != "$(readlink releases/newer/latest)"

echo "== 4. diff between profiles"
python3 -m argeement diff releases/pinned/latest releases/newer/latest --out "$T/xdiff" > /dev/null
grep -q "profile: pinned" "$T/xdiff/diff_summary.md"
grep -q "entry_added" "$T/xdiff/diff.tsv"

echo "== 4b. package with diff summary (second release of the profile)"
sleep 1
THREADS=2 FORCE=1 ./update.sh "$T/pinned.yaml" > "$T/log4b" 2>&1 || { cat "$T/log4b"; exit 1; }
python3 -m argeement package --release releases/pinned/latest > /dev/null 2>&1
grep -q "Changes since the previous release" releases/pinned/latest/package/RELEASE_NOTES.md
# the release notes describe the point-mutation tables (counts from manifest export_tables)
grep -q "^## Point mutations" releases/pinned/latest/package/RELEASE_NOTES.md
grep -q "mut_changes.tsv" releases/pinned/latest/package/RELEASE_NOTES.md
grep -q "at genus level and .* at species level" releases/pinned/latest/package/RELEASE_NOTES.md
# the Zenodo metadata link the preprint and mention the point mutations (dry run, no token needed)
python3 -m argeement zenodo --package releases/pinned/latest/package --dry-run 2>/dev/null \
    | grep -q '10.64898/2026.11.17.767227'
ls releases/pinned/latest/package/argeement-pinned-*.tar.gz > /dev/null
# the summary page has the point-mutation section, built from the exported tables only
python3 -m argeement site --release releases/pinned/latest --out "$T/site" --config site.yaml > /dev/null 2>&1
grep -q "<h2>Point mutations</h2>" "$T/site/index.html"
grep -q '"mutations"' "$T/site/summary.json"

echo "== 5. lookup: prints the versions of the release"
python3 -m argeement lookup --release releases/pinned/latest --from resfinder --to card \
    --names blaTEM-1B 2>&1 >/dev/null | grep -q "\[pinned\]"

echo "== 6. different version: the run must stop"
sed 's/expect_version: "4.0.1"/expect_version: "9.9.9"/' "$T/pinned.yaml" > "$T/bad.yaml"
if THREADS=2 FORCE=1 ./update.sh "$T/bad.yaml" > "$T/log6" 2>&1; then
    echo "ERROR: the version check did not stop the run"; exit 1
fi
grep -q "but the profile expects" "$T/log6"

echo "== 7. ref with a plain (non-git) directory: the run must stop"
cat > "$T/badref.yaml" << YAML
profile: badref
mmseqs: $(command -v mmseqs)
databases:
  card: {local: $T/v1/card}
  amrfinder: {local: $T/v1/amrfinder}
  resfinder: {local: $T/v1/resfinder, ref: "$OLD"}
  pointfinder: {enabled: false}
  disinfinder: {enabled: false}
YAML
if THREADS=2 ./update.sh "$T/badref.yaml" > "$T/log7" 2>&1; then
    echo "ERROR: ref with a non-git directory did not stop the run"; exit 1
fi
grep -q "is not a git repository" "$T/log7"

rm -rf "$T"
echo "Pipeline test passed."
