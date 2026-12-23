#!/bin/bash
#SBATCH -J pyscenic_ctx
#SBATCH -o pyscenic_ctx.%j.out
#SBATCH -e pyscenic_ctx.%j.err
#SBATCH -N 1
#SBATCH -n 16
#SBATCH -p ojcompute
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

pyscenic ctx \
  adj.sample.tsv \
  hg19-tss-centered-5kb-7species.mc9nr.genes_vs_motifs.rankings.feather \
  --annotations_fname motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl \
  --expression_mtx_fname bd_count.loom \
  --output reg.csv \
  --num_workers 16 \
  --mask_dropouts

echo "Job finished at: $(date)"

