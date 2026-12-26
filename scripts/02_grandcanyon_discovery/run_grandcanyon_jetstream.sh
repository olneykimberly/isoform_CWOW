#!/usr/bin/env bash
#SBATCH --job-name=gc_jetstream
#SBATCH --partition=compute
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=7-00:00:00
# Run GrandCanyon (local Jetstream) for every individual that passed the JSON check, at most
# MAX_PARALLEL controllers at a time (SLURM array throttle). Each array task is one individual's
# Jetstream controller: a small, long job that submits that individual's GrandCanyon tasks.
#
#   bash scripts/02_grandcanyon_discovery/run_grandcanyon_jetstream.sh          # list + submit
#   bash scripts/02_grandcanyon_discovery/run_grandcanyon_jetstream.sh -n       # list only
#   MAX_PARALLEL=10 EXCLUDE="CWOW_NA99187" bash .../run_grandcanyon_jetstream.sh
#
# Re-run the same command after failures: individuals with a finished with_sr rescued GTF are
# skipped, and Jetstream resumes the others (finished tasks are kept, failed ones retried).
# Stop everything with: scancel -n gc_jetstream   (running GrandCanyon task jobs keep running)
set -euo pipefail

REPO=/tgen_labs/jfryer/kolney/LBD_CWOW/isoform_CWOW
GC=$REPO/results/02_grandcanyon_discovery
CHECK=$GC/grandcanyon_rerun/jsons_check.tsv            # 185 rerun (XY) individuals; never *.json
LOGDIR=$GC/grandcanyon_rerun/jetstream_logs
LIST=$GC/grandcanyon_rerun/jetstream_projects.tsv       # project <tab> json <tab> sample
PIPELINE=grandcanyon@1.0.0.dev
PIPELINE_YAML=/tgen_labs/jfryer/kolney/tools/pipelines/GrandCanyon/pipeline.yaml
CONDA_SH=/tgen_labs/jfryer/kolney/tools/miniconda3/etc/profile.d/conda.sh
MAX_PARALLEL=${MAX_PARALLEL:-30}
EXCLUDE=${EXCLUDE:-CWOW_NA99187}                        # test individual, run by hand; space-separated

finished() {  # $1 project dir, $2 sample name
  [[ -n $(find "$1" -name "$2.sqanti3_with_sr_rescued.gtf" -size +0 -print -quit 2>/dev/null) ]]
}

# ---------------------------------------------------------------- array task: one individual
if [[ -n ${SLURM_ARRAY_TASK_ID:-} ]]; then
  IFS=$'\t' read -r proj json sample < <(sed -n "${SLURM_ARRAY_TASK_ID}p" "$LIST")
  P=$GC/grandcanyon_results/$proj/$proj
  echo "[$(date '+%F %T')] $proj ($sample) on $(hostname); project $P"
  if finished "$P" "$sample"; then echo "already finished"; exit 0; fi
  source "$CONDA_SH"; set +u; conda activate jetstream_v1.7.4; set -u
  mkdir -p "$P"
  [[ -f $P/jetstream/project.yaml ]] || jetstream init "$P" -C "$json"
  cd "$P"
  # -C again is required: Jetstream 1.7.4 lets the pipeline's default constants override the
  # project's (without it: TGen default genome/GTF instead of the sex-matched genome).
  jetstream pipelines "$PIPELINE" -p . -C "$json" >> "$P/log.out" 2>&1 && rc=0 || rc=$?
  if finished "$P" "$sample"; then echo "[$(date '+%F %T')] done"; exit 0; fi
  echo "[$(date '+%F %T')] jetstream exit $rc, no rescued GTF; see $P/log.out and 'jetstream tasks -p $P'"
  exit 1
fi

# ---------------------------------------------------------------- launcher: build list, submit
# SQANTI3 image must be a local SIF (ghcr.io/tgen/containers/sqanti3 is private: every task would fail)
img=$(awk '/^    sqanti3:/{getline; print $2; exit}' "$PIPELINE_YAML")
[[ $img == *.sif && -s $img ]] || { echo "pipeline.yaml sqanti3 container is '$img', not a local .sif: fix that first" >&2; exit 1; }

total=0; skipped_done=0; skipped_excl=0
: > "$LIST.tmp"
while IFS=$'\t' read -r sample json status _; do
  [[ $status == pass ]] || continue
  total=$((total+1))
  proj=$(basename "$json" .json)
  [[ " $EXCLUDE " == *" $proj "* ]] && { skipped_excl=$((skipped_excl+1)); continue; }
  finished "$GC/grandcanyon_results/$proj/$proj" "$sample" && { skipped_done=$((skipped_done+1)); continue; }
  printf '%s\t%s\t%s\n' "$proj" "$REPO/$json" "$sample" >> "$LIST.tmp"
done < <(tail -n +2 "$CHECK")
n=$(wc -l < "$LIST.tmp")
echo "pass: $total   finished: $skipped_done   excluded: $skipped_excl ($EXCLUDE)   to run: $n"
echo "SQANTI3 image: $img"
(( n > 0 )) || { rm -f "$LIST.tmp"; echo "nothing to run"; exit 0; }

if [[ ${1:-} == -n ]]; then head -5 "$LIST.tmp"; echo "(list only: $LIST.tmp)"; exit 0; fi
if squeue -h -u "$USER" -n gc_jetstream | grep -q .; then
  echo "gc_jetstream jobs are still queued/running; let them finish or scancel -n gc_jetstream first" >&2; exit 1
fi
mv "$LIST.tmp" "$LIST"
mkdir -p "$LOGDIR"
sbatch --array=1-"$n"%"$MAX_PARALLEL" -o "$LOGDIR/gc_%A_%a.out" "$0"
echo "array task i = line i of $LIST; per-individual Jetstream log: grandcanyon_results/<project>/<project>/log.out"
