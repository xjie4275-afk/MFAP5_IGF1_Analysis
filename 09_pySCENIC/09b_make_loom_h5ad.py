import os, sys
os.getcwd()
os.listdir(os.getcwd()) 
# 设置工作目录
os.chdir("E:..")
import loompy as lp;
import numpy as np;
import scanpy as sc;

x=sc.read_csv("pbmc3k.csv");
row_attrs = {"Gene": np.array(x.var_names),};
col_attrs = {"CellID": np.array(x.obs_names)};
lp.create("bd_count.loom",x.X.transpose(),row_attrs,col_attrs);