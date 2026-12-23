# Validation report — v3 author-review package

## Executed in the preparation environment

- Python: 3.12.16.
- `python -m unittest discover -s tests -v`: **13 passed, 1 skipped (14 total)**.
  Tests cover raw-matrix dimension, integer-count and identifier validation,
  metadata/embedding alignment, AUCell conversion, featureCounts sample/gene
  mappings and wound-area normalization, including missing and invalid data.
- The loom/h5ad integration test was skipped because loompy/anndata were not
  installed. This is not a pass.
- `python -m compileall`: passed for Python analysis and test scripts.
- `bash -n`: passed for the two Bash pipeline scripts.
- The wound-closure CLI was run with synthetic data in a temporary folder:
  two baseline observations gave zero closure, with day-7 values 50% and 75%.
  The temporary output was removed.

## Not executed

R/Rscript, original raw/processed research inputs, CellChat, MiloR, pySCENIC,
CellOracle and their complete dependent environments were not available.
Consequently R parsing, R integration tests, full real-data runs, exact figure
reproduction, and the GitHub Actions workflow are **not verified in this environment**.
The conda environment specifications have not been dependency-solved.
There is no claim that all modules reproduce the manuscript's exact results.

## Required before deposition

1. Restore actual historical package versions and run `Rscript tests/parse_all.R`.
2. Run `Rscript tests/smoke_test.R` and `Rscript tests/smoke_bulk.R` in the
   working analysis environment; run the Python optional-format test with
   loompy/anndata installed in the intended environment.
3. Supply verified original datasets, metadata, cell annotation, gene sets and
   model settings, then run each module. Review `results/logs/run_status.csv`,
   any optional-analysis errors, and the actual output tables/plots.
4. Check every figure with the final manuscript. Confirm each statistical
   design and analysis parameter using original records, not manuscript
   expectations. Do not replace results with target published values.

## Test execution log

```text
test_verified_mapping (test_python.TestFeatureCounts.test_verified_mapping) ... ok
test_auc_duplicates (test_python.TestSeuratExport.test_auc_duplicates) ... ok
test_auc_order_and_values (test_python.TestSeuratExport.test_auc_order_and_values) ... ok
test_bad_shape (test_python.TestSeuratExport.test_bad_shape) ... ok
test_duplicate_cell (test_python.TestSeuratExport.test_duplicate_cell) ... ok
test_fractional (test_python.TestSeuratExport.test_fractional) ... ok
test_mismatched_metadata (test_python.TestSeuratExport.test_mismatched_metadata) ... ok
test_validation_alignment (test_python.TestSeuratExport.test_validation_alignment) ... ok
test_written_files (test_python.TestSeuratExport.test_written_files) ... skipped 'optional loompy/anndata unavailable'
test_actual_formula (test_wound_closure.TestWoundClosure.test_actual_formula) ... ok
test_duplicate_record (test_wound_closure.TestWoundClosure.test_duplicate_record) ... ok
test_group_switch (test_wound_closure.TestWoundClosure.test_group_switch) ... ok
test_missing_baseline (test_wound_closure.TestWoundClosure.test_missing_baseline) ... ok
test_nonpositive_baseline (test_wound_closure.TestWoundClosure.test_nonpositive_baseline) ... ok

----------------------------------------------------------------------
Ran 14 tests in 0.078s

OK (skipped=1)
{"genes": 3, "cells": 2, "nonzero_entries": 4, "mode": "validation_only"}
```
