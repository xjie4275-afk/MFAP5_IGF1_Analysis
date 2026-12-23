"""Independent test fixtures, not research data. Run python -m unittest discover -s tests -v."""
import importlib.util
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
import numpy as np
import pandas as pd
from scipy.io import mmwrite
from scipy.sparse import csr_matrix

def load(name):
    matches=list(Path(__file__).resolve().parents[1].rglob(name))
    if len(matches)!=1: raise RuntimeError(f"Expected one module for {name}: {matches}")
    path=matches[0]
    spec=importlib.util.spec_from_file_location(path.stem,path)
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
convert=load("09b_make_loom_h5ad.py")
auc=load("09d_export_auc.py")

class TestSeuratExport(unittest.TestCase):
    def setUp(self):
        self.tmp=TemporaryDirectory();self.root=Path(self.tmp.name)
        (self.root/"genes.txt").write_text("MFAP4\nMFAP5\nIGF1\n")
        (self.root/"cells.txt").write_text("C1\nC2\n")
        mmwrite(self.root/"fib_counts.mtx",csr_matrix([[2,0],[4,8],[0,7]]))
        # Deliberately opposite order, which must be corrected.
        pd.DataFrame({"cell":["C2","C1"],"donor":["D2","D1"],"group":["DFU_H","DFU_nH"],"fib_cluster":["c01","c02"]}).to_csv(self.root/"metadata.csv",index=False)
        pd.DataFrame({"cell":["C2","C1"],"UMAP1":[9.,1.],"UMAP2":[8.,2.]}).to_csv(self.root/"umap.csv",index=False)
    def tearDown(self): self.tmp.cleanup()
    def test_validation_alignment(self):
        mat,g,c,meta,emb=convert.load_export(self.root)
        self.assertEqual(mat.shape,(3,2));self.assertEqual(c,["C1","C2"])
        self.assertEqual(meta.loc["C1","donor"],"D1")
        np.testing.assert_array_equal(emb,[[1.,2.],[9.,8.]])
        rep=convert.convert(self.root,True);self.assertEqual(rep["nonzero_entries"],4)
    def test_bad_shape(self):
        mmwrite(self.root/"fib_counts.mtx",csr_matrix([[2,0],[4,8]]))
        with self.assertRaisesRegex(ValueError,"shape"):convert.load_export(self.root)
    def test_fractional(self):
        mmwrite(self.root/"fib_counts.mtx",csr_matrix([[2.1,0],[4,8],[0,7]]))
        with self.assertRaisesRegex(ValueError,"integer"):convert.load_export(self.root)
    def test_duplicate_cell(self):
        (self.root/"cells.txt").write_text("C1\nC1\n")
        with self.assertRaisesRegex(ValueError,"duplicate"):convert.load_export(self.root)
    def test_mismatched_metadata(self):
        p=self.root/"metadata.csv";p.write_text(p.read_text().replace("C2","C99"))
        with self.assertRaisesRegex(ValueError,"mismatch"):convert.load_export(self.root)
    @unittest.skipUnless(importlib.util.find_spec("loompy") and importlib.util.find_spec("anndata"),"optional loompy/anndata unavailable")
    def test_written_files(self):
        convert.convert(self.root)
        self.assertTrue((self.root/"fibroblasts.loom").exists())
        self.assertTrue((self.root/"fibroblasts_raw.h5ad").exists())
    def test_auc_order_and_values(self):
        arr=np.array([(0.1,0.4),(0.2,0.5)],dtype=[("TWIST1(+)",float),("STAT1(+)",float)])
        df=auc.make_auc_table(arr,[b"C1",b"C2"])
        self.assertEqual(list(df.columns),["cell","TWIST1(+)","STAT1(+)"])
        self.assertAlmostEqual(df.loc[1,"TWIST1(+)"],.2)
    def test_auc_duplicates(self):
        arr=np.array([(0.1,),(0.2,)],dtype=[("TWIST1(+)",float)])
        with self.assertRaisesRegex(ValueError,"duplicate"):auc.make_auc_table(arr,["C1","C1"])

class TestFeatureCounts(unittest.TestCase):
    def test_verified_mapping(self):
        fc=load("04b_featurecounts_to_matrix.py")
        with TemporaryDirectory() as d:
            root=Path(d)
            (root/"fc.tsv").write_text("# test only\nGeneid\tChr\tLength\tS1.bam\tS2.bam\nENSG1\t1\t100\t5\t8\nENSG2\t1\t100\t2\t6\n")
            (root/"map.csv").write_text("gene_id,gene_symbol\nENSG1,MFAP4\nENSG2,MFAP5\n")
            (root/"samples.csv").write_text("fc_column,sample\nS2.bam,002\nS1.bam,001\n")
            df=fc.convert(root/"fc.tsv",root/"map.csv",root/"samples.csv",root/"counts.csv")
            self.assertEqual(list(df.columns),["002","001"])
            self.assertEqual(df.loc["MFAP4","002"],8)
            self.assertTrue((root/"counts.csv").exists())
            (root/"map.csv").write_text("gene_id,gene_symbol\nENSG1,MFAP4\n")
            with self.assertRaisesRegex(ValueError,"no verified symbol"):fc.convert(root/"fc.tsv",root/"map.csv",root/"samples.csv",root/"counts.csv")

if __name__=="__main__":unittest.main()
