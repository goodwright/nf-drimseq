#!/bin/bash
# Example SLURM launcher. Submits the Nextflow head job, which then submits one SLURM job
# per contrast. The head job needs little CPU or memory but runs until all contrasts finish.
#SBATCH --job-name=nf-drimseq
#SBATCH -p cpu
#SBATCH -c 1
#SBATCH --mem=4G
#SBATCH --time=24:00:00
#SBATCH --output=nf_drimseq_%j.log
#SBATCH --error=nf_drimseq_%j.err

set -euo pipefail

# ---- Settings -------------------------------------------------------------------
PIPELINE=/path/to/nf-drimseq          # this pipeline folder
PARAMS=/path/to/params.yaml           # parameters for this dataset
RUNDIR=/path/to/run_folder            # launch folder; Nextflow's work/ and .nextflow/ go here
EXTRA_CONFIG=""                       # optional institutional Nextflow config, passed with -c

# ---- Java and Nextflow ----------------------------------------------------------
# Requires Java 17+ and Nextflow 24.04+ on PATH (e.g. via module load or conda activate)
export NXF_OPTS='-Xms1g -Xmx3g'
export NXF_SINGULARITY_CACHEDIR=${NXF_SINGULARITY_CACHEDIR:-$HOME/.singularity_cache}

# ---- Run ------------------------------------------------------------------------
mkdir -p "$RUNDIR"
cd "$RUNDIR"

nextflow ${EXTRA_CONFIG:+-c "$EXTRA_CONFIG"} \
    run "$PIPELINE/main.nf" \
    -profile singularity,slurm \
    -params-file "$PARAMS" \
    -resume
