#!/usr/bin/env bash

# Shared HPC environment initialization

initialize_hpc() {

    export PROJECT_DIR="${PROJECT_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}"

    cd "$PROJECT_DIR"

    if [ ! -d scripts ] || [ ! -d data/metadata ]; then
        echo "Invalid project directory: $PROJECT_DIR" >&2
        return 1
    fi

    mkdir -p logs

    export OPENBLAS_NUM_THREADS=1
    export OMP_NUM_THREADS=1
    export MKL_NUM_THREADS=1
    export NUMEXPR_NUM_THREADS=1

    export PATH="$HOME/bin:$PATH"

    if [ -f /etc/profile.d/modules.sh ]; then
        source /etc/profile.d/modules.sh
    fi

    if [ "${LOAD_EXPANSE_MODULES:-true}" = true ]; then
        module load cpu
        module load slurm
    fi
}


activate_analysis_environment() {

    local environment="$1"

    if [ -n "$environment" ]; then

        local micromamba_bin="${MICROMAMBA_EXE:-micromamba}"

        eval "$("$micromamba_bin" shell hook -s bash)"

        micromamba activate "$environment"

    fi

    command -v Rscript >/dev/null 2>&1 || {
        echo "Rscript is unavailable." >&2
        return 1
    }
}


activate_nextflow_environment() {

    if [ "${LOAD_EXPANSE_MODULES:-true}" = true ]; then
        module load singularitypro/4.1.2
        module load anaconda3/2021.05/q4munrg
    fi

    if [ -n "${NEXTFLOW_ENV:-}" ]; then

        source "$(conda info --base)/etc/profile.d/conda.sh"

        conda activate "$NEXTFLOW_ENV"

    fi
}
