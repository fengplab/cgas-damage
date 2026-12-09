#!/bin/bash
#SBATCH --job-name=liftover_confident
#SBATCH --partition=defq
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --mail-user=bradlem9@ccf.org
#SBATCH --mail-type=END
#SBATCH --output=logs/%x_%j.log
# Confident per-tile liftover map (source assembly -> T2T) and its complement.
# One-off setup step, too large for the login node. Submit from the project directory on BeeGFS (the
# repository clone), after creating logs/ once (Slurm does not create the --output directory):
#   mkdir -p logs
#   sbatch setup/liftover_confident.sbatch <options of setup/liftover_confident.sh>
# The step itself also writes logs/liftover_confident_<YYYYmmdd-HHMMSS>.log with its inputs, versions and outputs.
# UNVERIFIED: that pixi is on PATH on the compute nodes (it is installed per user, not as a module).
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?submit this with sbatch from the project directory}"
case "$PWD" in
    /home/bradlem9/isilon/*) echo "Submit from the project directory on BeeGFS, not NFS" >&2; exit 1 ;;
esac
[[ -f pixi.toml && -f setup/liftover_confident.sh ]] || { echo "submit from the repository root (no pixi.toml / setup/ here)" >&2; exit 1; }
pixi run -e setup bash setup/liftover_confident.sh "$@"
