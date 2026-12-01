#!/usr/bin/env bash
# gffbase on the benchmark's 30 genomes, after the benchmark (PROTOCOL.md, section 15).
#
#   bash benchmark/run_gffbase.sh WORK
#
# WORK is the benchmark's folder, the one run.sh was given: its inputs/ hold the
# 30 files the benchmark read, its env/ the benchmark's Python, its
# results/truth/ the reference counts. This script reads those and adds
#
#   WORK/env-gffbase/        gffbase 0.3.0, in its own environment
#   WORK/results-gffbase/    compare_loaders.tsv, compare_cases.tsv, compare/,
#                            kills.tsv, kills_complete.tsv, environment/
#   WORK/gffbase-results.tar.gz   the results, without the reference counts
#
# and changes nothing of the benchmark's own results. Run it from a committed
# checkout; a second copy in the same WORK stops at once. Settings:
#   JOBS=4           genomes loaded at a time
#   TIMEOUT=43200    seconds before a load is stopped
#   PY=WORK/env/bin/python   the benchmark's Python
#   GENOMES="ACC ..."  only these genomes (for a trial; the results are not used)
#   ALLOW_DIRTY=1      run from a checkout with uncommitted changes (trial only)
set -uo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
BENCH="$REPO/benchmark"
WORK=$(realpath -m "${1:?usage: bash benchmark/run_gffbase.sh WORK}")
INPUTS="$WORK/inputs"
RESULTS="$WORK/results-gffbase"
SCRATCH="$WORK/work-gffbase"
LOGS="$WORK/logs-gffbase"
PY=${PY:-$WORK/env/bin/python}
GB_ENV="$WORK/env-gffbase"
GFFBASE_VERSION=0.3.0
JOBS=${JOBS:-4}
TIMEOUT=${TIMEOUT:-43200}

[ -d "$INPUTS" ] || { echo "no inputs/ in $WORK: give the benchmark's folder"; exit 1; }
[ -x "$PY" ] || { echo "no Python for the benchmark at $PY"; exit 1; }
mkdir -p "$RESULTS" "$SCRATCH" "$LOGS" || { echo "cannot write in $WORK"; exit 1; }
exec 9> "$WORK/.gffbase.lock"
flock -n 9 || { echo "run_gffbase.sh is already running in $WORK"; exit 1; }
exec > >(tee -a "$LOGS/run.log") 2>&1
say() { echo "$(date -u +%FT%TZ)  $*"; }

cd "$REPO" || exit 1
if [ -n "$(git status --porcelain --untracked-files=no)" ] && [ "${ALLOW_DIRTY:-0}" != 1 ]; then
  echo "This checkout has uncommitted changes; the comparison runs from a committed one."
  exit 1
fi
say "# gffbase comparison, $(git describe --always --tags) ($(git rev-parse HEAD))"
say "# host: $(uname -srm); cpus: $(nproc); $(free -g | awk '/^Mem:/ {print "RAM " $2 " GB"}')"

role() {  # the accessions with this role in the genome table, as run.sh reads them
  local wanted=" ${GENOMES:-} "
  grep -v '^#' "$BENCH/genomes.tsv" | tail -n +2 | awk -F'\t' -v r="$1" '$8 ~ "(^|,)"r"(,|$)" {print $1}' \
    | while read -r acc; do [ -z "${GENOMES:-}" ] || [[ "$wanted" == *" $acc "* ]] && echo "$acc"; done
}

# --- gffbase, in its own environment -------------------------------------------------
if ! "$GB_ENV/bin/python" -c "import gffbase, sys; sys.exit(gffbase.__version__ != '$GFFBASE_VERSION')" 2>/dev/null; then
  say "installing gffbase $GFFBASE_VERSION into $GB_ENV"
  rm -rf "$GB_ENV"
  "$PY" -m venv "$GB_ENV" && "$GB_ENV/bin/pip" install -q "gffbase==$GFFBASE_VERSION" \
    || { echo "could not install gffbase $GFFBASE_VERSION"; exit 1; }
fi
export BENCH_GFFBASE_PYTHON="$GB_ENV/bin/python"
mkdir -p "$RESULTS/environment"
{
  echo "commit $(git rev-parse HEAD)"; echo "describe $(git describe --always --tags)"
  echo "started $(date -u +%FT%TZ)"; echo "host $(uname -srm), $(nproc) cpus"
  echo "jobs $JOBS"; echo "timeout_s $TIMEOUT"
  "$BENCH_GFFBASE_PYTHON" -c "import gffbase, duckdb, pyarrow, sys; print('gffbase', gffbase.__version__); print('duckdb', duckdb.__version__); print('pyarrow', pyarrow.__version__); print('python', sys.version.split()[0])"
} > "$RESULTS/environment/versions.txt"
"$GB_ENV/bin/pip" freeze > "$RESULTS/environment/env-gffbase-pip.txt"

# --- the input files and the reference counts ----------------------------------------
mapfile -t ACCESSIONS < <(role compare)
missing=0
for acc in "${ACCESSIONS[@]}"; do
  [ -s "$INPUTS/$acc/genomic.gff" ] || { echo "$acc: no $INPUTS/$acc/genomic.gff"; missing=1; }
done
[ $missing -eq 0 ] || exit 1
say "checking the ${#ACCESSIONS[@]} files against the census's MD5"
"$PY" - "$REPO/survey/results/survey.tsv" "$INPUTS" "${ACCESSIONS[@]}" <<'EOF' || exit 1
import csv, hashlib, sys
from pathlib import Path
survey, inputs, wanted = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3:]
md5 = {row["accession"]: row["file_md5"] for row in csv.DictReader(survey.open(), delimiter="\t")}
bad = []
for accession in wanted:
    digest = hashlib.md5()
    with (inputs / accession / "genomic.gff").open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    if digest.hexdigest() != md5.get(accession):
        bad.append(accession)
if bad:
    sys.exit("not the files the benchmark read: " + ", ".join(bad))
print(f"all {len(wanted)} files are the ones the benchmark read")
EOF
mkdir -p "$RESULTS/truth"
for acc in "${ACCESSIONS[@]}"; do
  if [ -s "$WORK/results/truth/$acc.sqlite" ]; then
    ln -sfn "$WORK/results/truth/$acc.sqlite" "$RESULTS/truth/$acc.sqlite"
  elif [ ! -s "$RESULTS/truth/$acc.sqlite" ]; then
    say "$acc: no reference count from the benchmark; building it"
    "$PY" "$BENCH/truth.py" "$INPUTS/$acc/genomic.gff" "$RESULTS/truth/$acc.sqlite" \
      --summary "$RESULTS/truth/$acc.json" > /dev/null || echo "$acc: truth.py failed"
  fi
done

# --- G1, G2: the loads and the comparison --------------------------------------------
for tool in gffbase-default gffbase; do
  say "=== $tool, $JOBS at a time"
  printf '%s\n' "${ACCESSIONS[@]}" | xargs -P "$JOBS" -I{} "$PY" "$BENCH/run_compare.py" {} \
    --tool "$tool" --inputs "$INPUTS" --work "$SCRATCH" --results "$RESULTS" \
    --timeout "$TIMEOUT" >> "$LOGS/$tool.log" 2>&1
  say "=== $tool: done"
done

# --- G3: interrupted loads -------------------------------------------------------------
for acc in $(role kills); do
  say "=== kills, $acc"
  "$PY" "$BENCH/kills.py" "$acc" --tool gffbase --trials 10 --inputs "$INPUTS" \
    --work "$SCRATCH" --results "$RESULTS" >> "$LOGS/kills.log" 2>&1 \
    || echo "$acc: kills.py failed, see $LOGS/kills.log"
done
echo "finished $(date -u +%FT%TZ)" >> "$RESULTS/environment/versions.txt"

# --- what to send back -------------------------------------------------------------------
cp "$LOGS"/*.log "$RESULTS/environment/" 2>/dev/null
tar -czf "$WORK/gffbase-results.tar.gz" -C "$WORK" --exclude=results-gffbase/truth results-gffbase
say "results: $WORK/gffbase-results.tar.gz ($(du -h "$WORK/gffbase-results.tar.gz" | cut -f1))"
"$PY" - "$RESULTS" <<'EOF'
import csv, sys
from pathlib import Path
rows = list(csv.DictReader((Path(sys.argv[1]) / "compare_loaders.tsv").open(), delimiter="\t"))
for tool in ("gffbase-default", "gffbase"):
    mine = [r for r in rows if r["tool"] == tool]
    loaded = [r for r in mine if r["outcome"] == "loaded"]
    lost = sum(int(r["lost"] or 0) for r in loaded)
    changed = sum(int(r["changed"] or 0) for r in loaded)
    print(f"{tool}: {len(loaded)} of {len(mine)} genomes loaded; "
          f"{lost:,} features lost, {changed:,} changed in those")
EOF
