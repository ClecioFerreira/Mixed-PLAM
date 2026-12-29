#!/bin/bash
#SBATCH --job-name=RMSE500
#SBATCH --partition=lo-core
#SBATCH --output=out/gp_%A_%a.out
#SBATCH --error=out/gp_%A_%a.err
#SBATCH --constraint=cpuonly
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=02-00:00:00

# 1000 replicações, no máximo 50 simultâneas
#SBATCH --array=1-1100%50

set -euo pipefail

module purge
module load r/4.6.1

mkdir -p RevInd500
mkdir -p out

Rscript RMSEInd500.R $SLURM_ARRAY_TASK_ID

