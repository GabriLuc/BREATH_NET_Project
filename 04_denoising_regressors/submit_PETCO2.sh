#!/usr/bin/env bash
#SBATCH --job-name=PhysIO_all
#SBATCH --time=01:30:00
#SBATCH --mem=12G
#SBATCH --cpus-per-task=1
#SBATCH --output=/project/3024015.01/derivatives/BM_output/slurm_logs/PETCO2_%j.log

set -euo pipefail

SCRIPT_PATH="/project/3024015.01/Script/PrePro_Den_Scripts/BREATH_NET_Project/04_denoising_regressors/PETCO2_regressor_AllSubject.m"

echo "Starting PETCO2 script regressor ${SLURM_JOB_ID} on $(hostname) at $(date)"
echo "Subject filter: ${SUBJECT_FILTER:-ALL}"

module load matlab
matlab -batch "run('${SCRIPT_PATH}')"

echo "Finished at $(date)"