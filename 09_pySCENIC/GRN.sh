#!/bin/bash
#SBATCH -J GRN
#SBATCH -o GRN.%j.out
#SBATCH -e GRN.%j.err
#SBATCH -p ojcompute
#SBATCH -N 1
#SBATCH --cpus-per-task=10
#SBATCH --mem=120G
#SBATCH -t 48:00:00

set -euo pipefail

cd $SLURM_SUBMIT_DIR

echo "=============================="
echo "Job started at: $(date)"
echo "Running on node: $(hostname)"
echo "Working directory: $(pwd)"
echo "Allocated CPUs: $SLURM_CPUS_PER_TASK"
echo "=============================="

# 防止 BLAS 线程爆炸
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

echo "Running pySCENIC GRN..."

pyscenic grn \
  --num_workers ${SLURM_CPUS_PER_TASK} \
  --output adj.sample.tsv \
  --method grnboost2 \
  bd_count.loom \
  hs_hgnc_tfs.txt

echo "=============================="
echo "Job finished at: $(date)"
echo "=============================="