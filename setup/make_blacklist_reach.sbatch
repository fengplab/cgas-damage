#!/bin/bash
#SBATCH --job-name=make_blacklist_reach
#SBATCH --partition=defq
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --mail-user=bradlem9@ccf.org
#SBATCH --mail-type=END
#SBATCH --output=logs/%x_%j.log
# Blacklist 1: T2T sequence the external data's assembly cannot reach (reciprocal-best chain).
# One-off setup step, too large for the login node. Submit from the project directory on BeeGFS (the
# repository clone), after creating logs/ once (Slurm does not create the --output directory):
#   mkdir -p logs
#   sbatch setup/make_blacklist_reach.sbatch <options of setup/make_blacklist_reach.sh>
# The step itself also writes logs/blacklist_reach_<YYYYmmdd-HHMMSS>.log with its inputs, versions and outputs.
# UNVERIFIED: that pixi is on PATH on the compute nodes (it is installed per user, not as a module).
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?submit this with sbatch from the project directory}"
case "$PWD" in
    /home/bradlem9/isilon/*) echo "Submit from the project directory on BeeGFS, not NFS" >&2; exit 1 ;;
esac
[[ -f pixi.toml && -f setup/make_blacklist_reach.sh ]] || { echo "submit from the repository root (no pixi.toml / setup/ here)" >&2; exit 1; }
pixi run -e setup bash setup/make_blacklist_reach.sh "$@"
