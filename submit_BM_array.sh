#!/usr/bin/env bash
# ========================================================================
# DONDERS HPC SLURM LAUNCHER: BREATHNET PHYSIOLOGY & BREATHMETRICS PIPELINE
# ========================================================================
# Usage:
#   1) Run ALL subjects in parallel (max 8 at once) + auto-merge Master Excels:
#        bash submit_BM_array.sh
#
#   2) Run ONE or MORE specific subjects (e.g., newly converted or updated subjects)
#      + automatically refresh all 3 Master Excels to include them:
#        bash submit_BM_array.sh sub-h017
#        bash submit_BM_array.sh sub-h010 sub-h019 sub-h030 sub-h031 sub-m011
# ========================================================================

set -euo pipefail

SCRIPT_DIR="/project/3024015.01/Script/PrePro_Den_Scripts/BREATH_NET_Project"
RAW_LOGS_DIR="/project/3024015.01/logs"
OUT_DIR="/project/3024015.01/derivatives/BM_output"
SLURM_LOG_DIR="${OUT_DIR}/slurm_logs"
MAX_CONCURRENT=8   # Keep polite on Donders MATLAB licenses

mkdir -p "${SLURM_LOG_DIR}"

# Build unique subject list per submission (prevents concurrent calls from overwriting each other)
SUB_LIST_FILE="${SLURM_LOG_DIR}/subject_list_$(date +%Y%m%d_%H%M%S)_$$.txt"
: > "${SUB_LIST_FILE}"
if [[ $# -ge 1 ]]; then
    for REQ_SUB in "$@"; do
        if [[ ! -d "${RAW_LOGS_DIR}/${REQ_SUB}" ]]; then
            echo "ERROR: Subject directory not found: ${RAW_LOGS_DIR}/${REQ_SUB}"
            exit 1
        fi
        echo "${REQ_SUB}" >> "${SUB_LIST_FILE}"
    done
    echo "Submitting $# requested subject(s): $*"
else
    find "${RAW_LOGS_DIR}" -mindepth 1 -maxdepth 1 -type d -name "sub-*" -printf "%f\n" | sort > "${SUB_LIST_FILE}"
    echo "Discovered $(wc -l < "${SUB_LIST_FILE}") subject(s) in ${RAW_LOGS_DIR}"
fi

N_SUBS=$(wc -l < "${SUB_LIST_FILE}")
if [[ "${N_SUBS}" -eq 0 ]]; then
    echo "ERROR: No sub-* directories found under ${RAW_LOGS_DIR}"
    exit 1
fi

# 1) Submit Slurm Job Array (1 independent MATLAB job per subject, max MAX_CONCURRENT at once)
ARRAY_JOB_ID=$(sbatch --parsable \
    --job-name=BM_pipe \
    --array=1-"${N_SUBS}"%"${MAX_CONCURRENT}" \
    --time=01:30:00 \
    --mem=12G \
    --cpus-per-task=2 \
    --output="${SLURM_LOG_DIR}/bm_%A_%a.log" \
    --wrap="SUB=\$(sed -n \"\${SLURM_ARRAY_TASK_ID}p\" \"${SUB_LIST_FILE}\") && echo \"[Task \${SLURM_ARRAY_TASK_ID}] Running BreathNet pipeline for \${SUB}\" && module load matlab && SUBJECT_FILTER=\"\${SUB}\" matlab -batch \"run('${SCRIPT_DIR}/run_BreathNet_Pipeline.m')\"")

echo "Submitted array job ID : ${ARRAY_JOB_ID} (${N_SUBS} subject(s), max ${MAX_CONCURRENT} concurrent)"

# 2) Chain automatic Master Excel merge job once all array tasks finish (afterany ensures
#    the Master Excels still compile even if 1 subject fails and needs debugging)
MERGE_JOB_ID=$(sbatch --parsable \
    --dependency=afterany:"${ARRAY_JOB_ID}" \
    --job-name=BM_merge \
    --time=00:15:00 \
    --mem=4G \
    --cpus-per-task=1 \
    --output="${SLURM_LOG_DIR}/bm_merge_%j.log" \
    --wrap="module load matlab && matlab -batch \"run('${SCRIPT_DIR}/merge_BreathNet_MasterExcels.m')\"")

echo "Submitted merge job ID : ${MERGE_JOB_ID} (runs automatically after array ${ARRAY_JOB_ID})"
echo ""
echo "Monitor progress with:"
echo "  squeue -u \$USER"
echo "  ls -lt ${SLURM_LOG_DIR} | head"
