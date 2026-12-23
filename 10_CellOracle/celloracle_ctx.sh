#!/bin/bash
#SBATCH -J celloracle
#SBATCH -p ojfat
#SBATCH -N 1
#SBATCH -n 16                   # CPU 核数
#SBATCH --mem=512G             # 内存！！CellOracle 很吃内存
#SBATCH -t 48:00:00            # 最长运行时间
#SBATCH -o celloracle_%j.out
#SBATCH -e celloracle_%j.err




# 防止 numpy/numba 抢线程
export OMP_NUM_THREADS=4
export MKL_NUM_THREADS=4
export OPENBLAS_NUM_THREADS=4
export NUMBA_NUM_THREADS=4


# 跑主脚本
python TWIST1_c01_healing_alignment.py