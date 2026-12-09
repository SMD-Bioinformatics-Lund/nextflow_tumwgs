"""Tests for bin/aggregate_biomarkers.py. Standard library only.

Run:  python3 -m unittest discover -s tests -v      (or: pytest tests/)
"""

import importlib.util
import json
import os
import shutil
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPT = os.path.join(HERE, "..", "bin", "aggregate_biomarkers.py")
spec = importlib.util.spec_from_file_location("aggregate_biomarkers", SCRIPT)
agg = importlib.util.module_from_spec(spec)
spec.loader.exec_module(agg)


class AggregateBiomarkersTest(unittest.TestCase):

    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.out = os.path.join(self.dir, "case1.bio.json")

    def tearDown(self):
        shutil.rmtree(self.dir)

    def read_out(self):
        with open(self.out) as fh:
            return json.load(fh)

    def test_tmb_is_embedded(self):
        tmb_json = os.path.join(self.dir, "case1.tmb.json")
        with open(tmb_json, "w") as fh:
            json.dump({"tmb_coding": 4.0, "flags": []}, fh)
        agg.main(["--id", "case1", "--out", self.out, "--tmb", tmb_json])
        result = self.read_out()
        self.assertEqual(result["id"], "case1")
        self.assertEqual(result["tmb"], {"tmb_coding": 4.0, "flags": []})

    def test_no_markers(self):
        agg.main(["--id", "case1", "--out", self.out])
        self.assertNotIn("tmb", self.read_out())

    def test_unsupported_markers_are_ignored(self):
        agg.main(["--id", "case1", "--out", self.out, "--hrd", "x.HRD.txt"])
        self.assertNotIn("hrd", self.read_out())


if __name__ == "__main__":
    unittest.main()
