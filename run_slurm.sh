#!/bin/bash
#SBATCH --job-name=cgas_damage_nf
#SBATCH --partition=defq
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --mail-user=bradlem9@ccf.org
#SBATCH --mail-type=END
#SBATCH --output=logs/%x_%j.log
# Nextflow head job. Submit from the project directory on BeeGFS (the repository clone):
#   mkdir -p logs        # once: Slurm does not create the --output directory
#   sbatch run_slurm.sh <run name> [extra nextflow options, e.g. --run_motifs true or -stub-run]
# stdout and stderr of this job go to logs/<job name>_<job id>.log; the Nextflow log goes to
# logs/nextflow_<run name>.log. Each run gets its own work directory (work_<run name>) so it can be removed on its
# own once its outputs are published to NFS.
set -euo pipefail
case "$PWD" in
    /home/bradlem9/isilon/*) echo "Launch from BeeGFS, not NFS (no file locking)" >&2; exit 1 ;;
esac
if [ "$#" -lt 1 ]; then
    echo "usage: sbatch run_slurm.sh <run name> [extra nextflow options]" >&2
    exit 1
fi
RUN="$1"; shift
module load nextflow singularity
export SINGULARITY_CACHEDIR="$PWD/.singularity/cache"
nextflow -log "logs/nextflow_${RUN}.log" run main.nf -profile slurm \
    -params-file conf/params_cluster.yaml \
    --run_name "$RUN" \
    -work-dir "work_${RUN}" \
    -resume "$@"
