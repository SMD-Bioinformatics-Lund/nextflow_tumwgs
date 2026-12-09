"""Tests for bin/calculate_tmb.py. Standard library only.

Run:  python3 -m unittest discover -s tests -v      (or: pytest tests/)
"""

import gzip
import importlib.util
import json
import os
import shutil
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPT = os.path.join(HERE, "..", "bin", "calculate_tmb.py")
spec = importlib.util.spec_from_file_location("calculate_tmb", SCRIPT)
tmb = importlib.util.module_from_spec(spec)
spec.loader.exec_module(tmb)

# Callable genome: chr1 and chr2, 1 Mb each -> 2 Mb.
CALLABLE = "1\t0\t1000000\n2\t0\t1000000\n"
# Callable CDS: two overlapping intervals that merge to chr1:100-500100 -> 0.5 Mb.
CALLABLE_CDS = "track name=cds\n1\t100\t300100\n1\t200000\t500100\n"

# (chrom, pos, ref, alt, filter, tumor "AD:AF:DP", normal "AD:AF:DP", note)
RECORDS = [
    ("1", 101, "C", "T", "PASS", "30,10:0.25:40", "20,0:0:20", "kept: coding SNV at CDS start, C>T"),
    ("1", 2000, "A", "AT", "PASS", "30,10:0.25:40", "20,0:0:20", "kept: coding indel"),
    ("1", 500101, "G", "C", "PASS", "30,10:0.25:40", "20,0:0:20", "kept: genome only (CDS end is exclusive)"),
    ("2", 8000, "G", "A", "PASS", "76,4:0.05:80", "20,0:0:20", "kept: exactly min VAF/alt, G>A"),
    ("2", 9000, "A", "G", "PASS", "15,5:.:20", "20,0:0:20", "kept: AF missing, VAF from AD"),
    ("2", 5000, "A", "G", "PASS", "30,10:0.25:40", "19,1:0.05:20", "rejected: normal_vaf"),
    ("2", 5500, "A", "G", "PASS", "30,10:0.25:40", "49,1:0.02:50", "rejected: normal_vaf (limit is exclusive)"),
    ("1", 3000, "A", "G", "PASS", "37,3:0.075:40", "20,0:0:20", "rejected: tumor_alt"),
    ("1", 4000, "A", "G", "PASS", "96,4:0.04:100", "20,0:0:20", "rejected: tumor_vaf"),
    ("1", 5000, "A", "G", "PASS", "9,10:0.5:19", "20,0:0:20", "rejected: tumor_dp"),
    ("1", 6000, "A", "G", "PASS", "30,10:0.25:40", "9,0:0:9", "rejected: normal_dp"),
    ("1", 7000, "A", "G", "LowQual", "30,10:0.25:40", "20,0:0:20", "rejected: not_pass"),
    ("3", 100, "A", "G", "PASS", "30,10:0.25:40", "20,0:0:20", "rejected: not_callable"),
]


def write_vcf(path, records, normal_first=True):
    samples = ["NORMAL1", "TUMOR1"] if normal_first else ["TUMOR1", "NORMAL1"]
    with gzip.open(path, "wt") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples) + "\n")
        for chrom, pos, ref, alt, filt, t, n, _ in records:
            cols = {"TUMOR1": "0/1:" + t, "NORMAL1": "0/0:" + n}
            fh.write("\t".join([chrom, str(pos), ".", ref, alt, "50", filt, ".", "GT:AD:AF:DP"]
                               + [cols[s] for s in samples]) + "\n")


class CalculateTmbTest(unittest.TestCase):

    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.callable = self.path("callable.bed", CALLABLE)
        self.callable_cds = self.path("callable_cds.bed", CALLABLE_CDS)
        self.vcf = os.path.join(self.dir, "case.vcf.gz")
        write_vcf(self.vcf, RECORDS)

    def tearDown(self):
        shutil.rmtree(self.dir)

    def path(self, name, text):
        p = os.path.join(self.dir, name)
        with open(p, "w") as fh:
            fh.write(text)
        return p

    def run_tmb(self, *extra, vcf=None):
        out_json = os.path.join(self.dir, "out.tmb.json")
        out_tsv = os.path.join(self.dir, "out.tmb.tsv")
        argv = ["--vcf", vcf or self.vcf, "--id", "case1", "--tumor-id", "TUMOR1",
                "--out-json", out_json, "--out-tsv", out_tsv]
        if "--tumor-only" not in extra:
            argv += ["--normal-id", "NORMAL1", "--callable", self.callable, "--callable-cds", self.callable_cds]
        tmb.main(argv + list(extra))
        with open(out_json) as fh:
            result = json.load(fh)
        with open(out_tsv) as fh:
            rows = [line.rstrip("\n").split("\t") for line in fh]
        return result, rows

    def test_counts_and_tmb(self):
        r, _ = self.run_tmb()
        self.assertEqual(r["n_coding_snv"], 1)
        self.assertEqual(r["n_coding_indel"], 1)
        self.assertEqual(r["n_genome_snv"], 4)
        self.assertEqual(r["n_genome_indel"], 1)
        self.assertEqual(r["callable_coding_mb"], 0.5)
        self.assertEqual(r["callable_genome_mb"], 2.0)
        self.assertEqual(r["tmb_coding"], 4.0)    # 2 / 0.5 Mb
        self.assertEqual(r["tmb_genome"], 2.5)    # 5 / 2.0 Mb
        self.assertEqual(r["ct_fraction"], 0.5)   # C>T + G>A out of 4 SNVs
        self.assertIsNone(r["reason"])

    def test_rejections(self):
        r, _ = self.run_tmb()
        self.assertEqual(r["rejected"], {
            "normal_vaf": 2, "tumor_alt": 1, "tumor_vaf": 1, "tumor_dp": 1,
            "normal_dp": 1, "not_pass": 1, "not_callable": 1,
        })

    def test_tsv_lists_counted_variants(self):
        _, rows = self.run_tmb()
        self.assertEqual(rows[0], tmb.TSV_COLUMNS)
        self.assertEqual(len(rows) - 1, 5)
        coding = {(row[0], row[1]) for row in rows[1:] if row[5] == "1"}
        self.assertEqual(coding, {("1", "101"), ("1", "2000")})

    def test_sample_order_does_not_matter(self):
        swapped = os.path.join(self.dir, "swapped.vcf.gz")
        write_vcf(swapped, RECORDS, normal_first=False)
        a, _ = self.run_tmb()
        b, _ = self.run_tmb(vcf=swapped)
        self.assertEqual(a, b)

    def test_threshold_options_change_counts(self):
        r, _ = self.run_tmb("--min-alt", "3")
        self.assertEqual(r["n_genome_snv"], 5)
        self.assertEqual(r["rejected"].get("tumor_alt"), None)

    def test_missing_sample_exits(self):
        with self.assertRaises(SystemExit):
            self.run_tmb("--tumor-id", "NOPE")

    def test_tumor_only(self):
        r, rows = self.run_tmb("--tumor-only")
        self.assertIsNone(r["tmb_coding"])
        self.assertIsNone(r["tmb_genome"])
        self.assertEqual(r["reason"], "tumor_only")
        self.assertEqual(r["flags"], [])
        self.assertEqual(rows, [tmb.TSV_COLUMNS])

    def test_flags(self):
        r, _ = self.run_tmb()
        self.assertEqual(r["flags"], ["low_callable"])  # test regions are tiny
        r, _ = self.run_tmb("--purity", "15", "--ffpe")
        self.assertEqual(r["flags"], ["low_purity", "ffpe", "low_callable"])
        r, _ = self.run_tmb("--purity", "0.4", "--min-callable-coding-mb", "0.1", "--min-callable-genome-mb", "1")
        self.assertEqual(r["flags"], [])

    def test_paired_requires_normal_and_beds(self):
        with self.assertRaises(SystemExit):
            tmb.parse_args(["--vcf", self.vcf, "--id", "c", "--tumor-id", "TUMOR1",
                            "--out-json", "x", "--out-tsv", "y"])

    def test_regions_merge_and_lookup(self):
        regions = tmb.Regions(self.callable_cds)
        self.assertEqual(regions.mb, 0.5)
        self.assertFalse(regions.contains("1", 99))
        self.assertTrue(regions.contains("1", 100))
        self.assertTrue(regions.contains("1", 300100))   # inside the merged overlap
        self.assertTrue(regions.contains("1", 500099))
        self.assertFalse(regions.contains("1", 500100))
        self.assertFalse(regions.contains("X", 1000))


if __name__ == "__main__":
    unittest.main()
