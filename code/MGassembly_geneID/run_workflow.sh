#!/bin/bash
#SBATCH --job-name=snakemake_workflow_MGassembly_geneID
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=240:00:00
#SBATCH --output=snakemake_master_%j.out
#SBATCH --error=snakemake_master_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=petersob@uwm.edu

# Any arguments given to this script are forwarded to snakemake, e.g.
#   sbatch run_workflow.sh --until fastp_qc_trim
#   sbatch run_workflow.sh -n
# They are stashed and the positional parameters cleared because `source`
# without arguments passes the caller's "$@" to the sourced script, which
# would make conda's activate script choke on them.
SNAKEMAKE_EXTRA_ARGS=("$@")
set --

# Activate the conda environment where Snakemake is installed
source /tank/data/LS/petersob/petersob/conda/bin/activate
conda activate snakemake_env

# Navigate to the workflow directory. SLURM_SUBMIT_DIR is the directory from
# which `sbatch` was invoked, so this script must be submitted from the
# workflow directory (the one containing the Snakefile and config.yaml).
cd "$SLURM_SUBMIT_DIR" || exit 1
if [[ ! -f Snakefile || ! -f config.yaml ]]; then
    echo "Error: Snakefile and/or config.yaml not found in $(pwd)." >&2
    echo "Submit this script from the MGassembly_geneID workflow directory." >&2
    exit 1
fi

# Make sure Apptainer is added to plat
export PATH=/usr/bin/apptainer:$PATH

echo "Starting Snakemake workflow on batch node..."
echo "Current directory: $(pwd)"
echo "Snakemake version: $(snakemake --version)"

# Bind mounts for Apptainer. The PLBS (scripts and HMM profiles) is mounted at /opt/plbs inside the
# container, and the processed-data directory (processed_data_root in
# config.yaml) and final-data directory (final_data_root) are bound at their
# absolute host paths so containerized rules can read from and write to them.
# A relative path is resolved against the workflow directory, matching how
# Snakemake interprets it.
#
# Symlink handling: /home/uwm/petersob/Data is a symlink to
# /tank/data/LS/petersob. Bind mounts cannot be placed *through* a
# symlink (a destination like /home/uwm/petersob/Data/... either dangles or
# fails silently), so all paths in config.yaml use the physical /tank/... path
# and the workshop directory is bound there (pwd -P guards against a symlinked
# path being reintroduced in config.yaml). The home directory is bound as well
# so that, if any /home/uwm/petersob/Data/... path does sneak in, the symlink
# exists inside the container and resolves onto the /tank bind. Snakemake sets
# --home <workdir>, which disables Apptainer's home auto-bind, so this must be
# requested explicitly.
PLBS_DIR="/tank/data/LS/petersob/Peterson_Lab_Bioinformatics_Scaffold"
# Read a "key: value" path from config.yaml (strips quotes and trailing
# comments). Needed because the bind paths below must be known before
# Snakemake starts, so this script re-reads the config itself.
read_config_path() {
    sed -nE "s/^$1:[[:space:]]*\"?([^\"#]*[^\"#[:space:]])\"?.*\$/\1/p" config.yaml
}
PROCESSED_DATA_ROOT=$(read_config_path processed_data_root)
if [[ -z "$PROCESSED_DATA_ROOT" ]]; then
    echo "Error: could not read processed_data_root from config.yaml." >&2
    exit 1
fi
FINAL_DATA_ROOT=$(read_config_path final_data_root)
if [[ -z "$FINAL_DATA_ROOT" ]]; then
    echo "Error: could not read final_data_root from config.yaml." >&2
    exit 1
fi
mkdir -p "$PROCESSED_DATA_ROOT" "$FINAL_DATA_ROOT"
WORKSHOP_DIR=$(cd "$PROCESSED_DATA_ROOT" && pwd -P)
FINAL_DIR=$(cd "$FINAL_DATA_ROOT" && pwd -P)
echo "Processed data directory (physical path): $WORKSHOP_DIR"
echo "Final data directory (physical path): $FINAL_DIR"
APPTAINER_BINDS="--bind ${PLBS_DIR}:/opt/plbs --bind ${WORKSHOP_DIR}:${WORKSHOP_DIR}:rw --bind ${FINAL_DIR}:${FINAL_DIR}:rw --bind ${HOME}:${HOME}"

# Run Snakemake with your profile
# The --profile slurm ensures that individual rules are submitted to Slurm
# by the Snakemake master process running on this batch node.
# --apptainer-args on the command line overrides the value in the profile.
# Extra arguments passed to this script (see top of file) are appended.
snakemake --workflow-profile profiles/slurm --keep-going --rerun-incomplete \
    --apptainer-args "${APPTAINER_BINDS}" "${SNAKEMAKE_EXTRA_ARGS[@]}"

echo "Snakemake workflow finished."