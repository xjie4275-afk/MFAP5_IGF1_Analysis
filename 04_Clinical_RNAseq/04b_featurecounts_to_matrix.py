"""Convert actual featureCounts output to a gene x sample CSV using verified ID mapping.
Required mapping: gene_id,gene_symbol; sample map: fc_column,sample.
No sample inference from filenames, no silent removal of unannotated genes.
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

def convert(count_path,mapping_path,samples_path,out,duplicates="error"):
    data=pd.read_csv(count_path,sep="\t",comment="#",dtype={"Geneid":str})
    if "Geneid" not in data or data.Geneid.duplicated().any():raise ValueError("Invalid featureCounts Geneid column")
    mapping=pd.read_csv(mapping_path,dtype=str,keep_default_na=False)
    samples=pd.read_csv(samples_path,dtype=str,keep_default_na=False)
    for df,cols in [(mapping,["gene_id","gene_symbol"]),(samples,["fc_column","sample"])]:
        if not set(cols).issubset(df.columns) or df[cols].eq("").any().any():raise ValueError(f"Missing required columns/values: {cols}")
    if mapping.gene_id.duplicated().any() or samples.fc_column.duplicated().any() or samples["sample"].duplicated().any():raise ValueError("Duplicate gene ID or sample mapping")
    if not set(samples.fc_column).issubset(data.columns):raise ValueError("Sample columns not matched")
    annotations=mapping.set_index("gene_id").gene_symbol.reindex(data.Geneid)
    if annotations.isna().any():raise ValueError("Some genes have no verified symbol mapping; resolve or document exclusions before conversion")
    x=data[list(samples.fc_column)].apply(pd.to_numeric,errors="raise")
    v=x.to_numpy(dtype=float)
    if not np.isfinite(v).all() or (v<0).any() or not np.allclose(v,np.round(v),rtol=0,atol=1e-7):raise ValueError("Expected integer raw counts")
    x.columns=list(samples["sample"]);x.index=pd.Index(annotations.to_numpy(),name="gene")
    if x.index.has_duplicates:
        if duplicates!="sum":raise ValueError("Duplicate symbols; explicitly choose --duplicates sum only for justified aggregation")
        x=x.groupby(level=0,sort=False).sum()
    out=Path(out);out.parent.mkdir(parents=True,exist_ok=True);x.to_csv(out)
    return x

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--counts",required=True);p.add_argument("--mapping",required=True)
    p.add_argument("--samples",required=True);p.add_argument("--out",default="data/clinical/counts.csv")
    p.add_argument("--duplicates",choices=["error","sum"],default="error")
    a=p.parse_args();convert(a.counts,a.mapping,a.samples,a.out,a.duplicates)
if __name__=="__main__": main()
