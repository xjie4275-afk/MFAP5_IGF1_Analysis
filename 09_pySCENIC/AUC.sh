#!/bin/bash
#SBATCH -J AUC
#SBATCH -o AUC.%j.out
#SBATCH -e AUC.%j.err
#SBATCH -N 1
#SBATCH -n 16
#SBATCH -p ojfat
#SBATCH -t 48:00:00
#SBATCH --mem=128G

set -euo pipefail

cd $SLURM_SUBMIT_DIR

echo "Job started at: $(date)"
echo "Running on node: $(hostname)"
echo "Working directory: $(pwd)"

# 防止 BLAS 线程过度并行（非常重要）
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1


pyscenic aucell \
  bd_count.loom \
  reg.csv \
  --output out_SCENIC.loom \
  --num_workers 16

echo "Job finished at: $(date)"

