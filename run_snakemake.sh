#!/bin/bash
# Run the pipeline on a Slurm cluster. This is the long-running "master" job:
# Snakemake submits one Slurm job per sample step and waits for them.
#
# Usage (from the project directory):
#     sbatch --account=<account> --partition=<partition> run_snakemake.sh [settings.yaml ...] [-- snakemake options]
#
# config/config.yaml is always loaded. YAML files given as arguments override it
# (later files win), e.g. config/local.yaml with your scratch path and Slurm
# account, then test/config.yaml to run only the 2 test samples:
#     sbatch --account=<account> run_snakemake.sh config/local.yaml test/config.yaml
# Anything after "--" is passed to snakemake, e.g. "-- --notemp" keeps the
# downloaded FASTQs and BAMs instead of deleting them once used.
#
# Needs the Snakemake env:  conda env create -f envs/snakemake.yaml
# (set SNAKEMAKE_ENV to use an env with a different name).
#SBATCH --time=30-00:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=8GB
#SBATCH --job-name=master_sn_pipeline
#SBATCH --output=slurm_%x_%j.out

eval "$(conda shell.bash hook)"
conda activate "${SNAKEMAKE_ENV:-ap2g-snakemake}"
set -euo pipefail

# sbatch runs a copy of this script, so use the directory it was submitted from.
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"
echo "starting $(date +"%F %T")"

# Arguments: settings files, then optionally "--" and extra snakemake options.
CONFIGS=(config/config.yaml)
EXTRA_ARGS=()
while [ $# -gt 0 ]; do
    if [ "$1" = "--" ]; then shift; EXTRA_ARGS=("$@"); break; fi
    CONFIGS+=("$1"); shift
done

# Read the execution settings from the merged config files.
eval "$(python - "${CONFIGS[@]}" <<'PY'
import shlex, sys, yaml

cfg = {}
for path in sys.argv[1:]:
    cfg.update(yaml.safe_load(open(path)) or {})
for key in ["samples_csv", "download_slots", "jobs", "retries", "latency_wait",
            "conda_prefix", "slurm_account", "slurm_partition"]:
    print(f"CFG_{key.upper()}={shlex.quote(str(cfg.get(key) or ''))}")
PY
)"

echo "config files:    ${CONFIGS[*]}"
echo "extra options:   ${EXTRA_ARGS[*]:-none}"
echo "samples_csv:     $CFG_SAMPLES_CSV"
echo "download_slots:  $CFG_DOWNLOAD_SLOTS"
echo "conda_prefix:    $CFG_CONDA_PREFIX"

SMK_ARGS=(-s Snakefile --configfile "${CONFIGS[@]}"
          --use-conda --conda-prefix "$CFG_CONDA_PREFIX")

# sbatch options for every per-rule job; logs go to logs/slurm/.
mkdir -p logs/slurm
SBATCH_CMD="sbatch --time={resources.time_min} --mem={resources.mem_mb}M --cpus-per-task={threads}"
SBATCH_CMD+=" --job-name={rule}-{jobid}"
SBATCH_CMD+=" --output=logs/slurm/smk-{rule}-{jobid}-%j.out --error=logs/slurm/smk-{rule}-{jobid}-%j.err"
[ -n "$CFG_SLURM_ACCOUNT" ] && SBATCH_CMD+=" --account=$CFG_SLURM_ACCOUNT"
[ -n "$CFG_SLURM_PARTITION" ] && SBATCH_CMD+=" --partition=$CFG_SLURM_PARTITION"

# Build the rule environments once here, so the cluster jobs don't all try to
# create them at the same time.
snakemake "${SMK_ARGS[@]}" --conda-create-envs-only --cores 1

# --keep-going: a few failed samples don't stop the rest. The exit status is held
# and re-raised after the end time is printed.
status=0
time snakemake "${SMK_ARGS[@]}" \
  --resources download_slots="$CFG_DOWNLOAD_SLOTS" \
  --jobs "$CFG_JOBS" --retries "$CFG_RETRIES" --latency-wait "$CFG_LATENCY_WAIT" \
  --keep-going --group-components fast=1 --rerun-incomplete \
  --cluster "$SBATCH_CMD" "${EXTRA_ARGS[@]}" || status=$?

echo "finished $(date +"%F %T") (snakemake exit status $status)"
exit $status
