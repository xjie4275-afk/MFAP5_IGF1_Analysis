"""Tests using invented fixtures, not animal measurements."""
import importlib.util
from pathlib import Path
import unittest
import pandas as pd
from numpy.testing import assert_allclose

path = Path(__file__).resolve().parents[1] / "11_Experimental_Statistics/12a_prepare_wound_closure.py"
spec = importlib.util.spec_from_file_location("wound_closure", path)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)


class TestWoundClosure(unittest.TestCase):
    def setUp(self):
        self.data = pd.DataFrame({"replicate": ["001", "001", "002", "002"],
                                  "group": ["A", "A", "B", "B"],
                                  "time": [0, 7, 0, 7],
                                  "area": [100, 50, 80, 100]})

    def test_actual_formula(self):
        result = mod.calculate_closure(self.data)
        assert_allclose(result["value"], [0, 50, 0, -25])
        self.assertEqual(list(result["replicate"]), ["001", "001", "002", "002"])

    def test_missing_baseline(self):
        with self.assertRaisesRegex(ValueError, "baseline"):
            mod.calculate_closure(self.data.iloc[1:])

    def test_duplicate_record(self):
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            mod.calculate_closure(pd.concat([self.data, self.data.iloc[:1]]))

    def test_nonpositive_baseline(self):
        self.data.loc[0, "area"] = 0
        with self.assertRaisesRegex(ValueError, "baseline"):
            mod.calculate_closure(self.data)

    def test_group_switch(self):
        self.data.loc[0, "group"] = "B"
        with self.assertRaisesRegex(ValueError, "group"):
            mod.calculate_closure(self.data)


if __name__ == "__main__":
    unittest.main()
