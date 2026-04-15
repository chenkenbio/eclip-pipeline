#!/usr/bin/env bash
# Run the eCLIP pipeline with one or more user-provided config files.
# Usage: bash run_pipeline.sh config1.yaml [config2.yaml ...]
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
SIF="${SCRIPT_DIR}/eclip-pipeline.sif"
SNAKEFILE="${SCRIPT_DIR}/Snakefile"
SKIPPER_PATCH="${SCRIPT_DIR}/patches/skipper-local.patch"
THREADS=${THREADS:-16}

if [[ ! -f "$SIF" ]]; then
    echo "ERROR: Apptainer image not found at $SIF"
    exit 1
fi

if [[ -d "${SCRIPT_DIR}/tools/skipper/.git" && -f "$SKIPPER_PATCH" ]]; then
    if git -C "${SCRIPT_DIR}/tools/skipper" apply --check "$SKIPPER_PATCH" >/dev/null 2>&1; then
        echo "Applying local skipper patch"
        git -C "${SCRIPT_DIR}/tools/skipper" apply "$SKIPPER_PATCH"
    fi
fi

if [[ $# -eq 0 ]]; then
    echo "Usage: bash run_pipeline.sh config1.yaml [config2.yaml ...]"
    echo "Examples:"
    echo "  bash run_pipeline.sh config/example_eclip.yaml"
    echo "  bash run_pipeline.sh /path/to/my_config.yaml"
    exit 1
fi

CONFIGS=("$@")

echo "========================================"
echo "eCLIP Pipeline Runner"
echo "Date: $(date)"
echo "Host: $(hostname)"
echo "Threads: ${THREADS}"
echo "SIF: ${SIF}"
echo "Configs: ${#CONFIGS[@]}"
echo "========================================"

for CONFIG in "${CONFIGS[@]}"; do
    CONFIG_NAME=$(basename "$CONFIG" .yaml)
    echo ""
    echo "========================================"
    echo "[$(date '+%H:%M:%S')] Starting: ${CONFIG_NAME}"
    echo "========================================"

    LOGFILE="${SCRIPT_DIR}/output/${CONFIG_NAME}/${CONFIG_NAME}.pipeline.log"
    mkdir -p "$(dirname "$LOGFILE")"

    apptainer exec \
        --bind "$HOME:$HOME" \
        --bind "/data0:/data0" \
        --bind "${SCRIPT_DIR}:${SCRIPT_DIR}" \
        "$SIF" \
        snakemake \
            --snakefile "$SNAKEFILE" \
            --configfile "$CONFIG" \
            --cores "$THREADS" \
            --rerun-incomplete \
            --printshellcmds \
        2>&1 | tee "$LOGFILE"

    echo "[$(date '+%H:%M:%S')] Finished: ${CONFIG_NAME}"
done

echo ""
echo "========================================"
echo "All pipelines complete: $(date)"
echo "========================================"
