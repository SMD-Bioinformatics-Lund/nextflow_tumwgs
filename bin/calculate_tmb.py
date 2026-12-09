#!/usr/bin/env python3
"""Tumor mutational burden (TMB) from a paired TNscope VCF.

Counts somatic SNVs and indels that pass read-level filters and fall in the callable regions, and divides
by the callable size in Mb. Two values are reported:

  tmb_coding  variants in callable coding regions (callable ∩ CDS) / callable coding Mb   (headline)
  tmb_genome  variants in callable regions / callable Mb                                   (secondary)

Synonymous coding variants are counted too (no consequence filter), so no annotation is needed.

Input VCF: TNscope genome-wide PASS calls, split to biallelic and normalised (bcftools norm -m -both).
Tumor and normal columns are found by sample name. Per sample: VAF from FORMAT/AF (from AD when AF is
missing), alt reads from FORMAT/AD, depth from FORMAT/DP (sum of AD when DP is missing).

Callable BEDs (made by CALLABLE_REGIONS): tumor and normal both above their minimum depth, minus the
blacklist. A variant is placed by its POS (the anchor base for indels).

Tumor-only cases (--tumor-only): TMB is not assessed; the JSON has null values and reason "tumor_only".

Flags warn about the result and never change it:
  low_purity    tumor purity below --low-purity (VAF filter loses true variants: TMB too low)
  ffpe          FFPE sample (C>T damage: TMB too high; see ct_fraction)
  low_callable  callable coding or genome size below the --min-callable-* values
"""

import argparse
import bisect
import gzip
import json
import sys

__version__ = "1.0"

TSV_COLUMNS = [
    "chrom", "pos", "ref", "alt", "type", "coding",
    "tumor_vaf", "tumor_alt", "tumor_dp", "normal_vaf", "normal_dp",
]


class Regions:
    """Merged intervals per chromosome (0-based, half-open), with a size in Mb."""

    def __init__(self, path):
        raw = {}
        with open_text(path) as fh:
            for line in fh:
                if not line.strip() or line.startswith(("#", "track", "browser")):
                    continue
                fields = line.rstrip("\n").split("\t")
                raw.setdefault(fields[0], []).append((int(fields[1]), int(fields[2])))

        self.starts = {}
        self.ends = {}
        total = 0
        for chrom, intervals in raw.items():
            intervals.sort()
            merged = []
            for start, end in intervals:
                if merged and start <= merged[-1][1]:
                    merged[-1][1] = max(merged[-1][1], end)
                else:
                    merged.append([start, end])
            self.starts[chrom] = [s for s, _ in merged]
            self.ends[chrom] = [e for _, e in merged]
            total += sum(e - s for s, e in merged)
        self.mb = total / 1e6

    def contains(self, chrom, pos0):
        """True if the 0-based position is inside an interval."""
        starts = self.starts.get(chrom)
        if not starts:
            return False
        i = bisect.bisect_right(starts, pos0) - 1
        return i >= 0 and pos0 < self.ends[chrom][i]


def open_text(path):
    with open(path, "rb") as fh:
        gzipped = fh.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt") if gzipped else open(path)


def to_float(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def sample_values(fmt_keys, sample_field):
    """VAF, alt reads and depth of one sample column. Missing values are None."""
    values = dict(zip(fmt_keys, sample_field.split(":")))

    ad = None
    if values.get("AD") not in (None, "."):
        parts = [to_float(x) for x in values["AD"].split(",")]
        if len(parts) >= 2 and None not in parts:
            ad = parts

    alt = ad[1] if ad else None
    depth = to_float(values.get("DP"))
    if depth is None and ad:
        depth = sum(ad)

    vaf = to_float(values.get("AF"))
    if vaf is None and ad and sum(ad) > 0:
        vaf = ad[1] / sum(ad)

    return vaf, alt, depth


def variant_type(ref, alt):
    return "snv" if len(ref) == 1 and len(alt) == 1 else "indel"


def is_ct(ref, alt):
    return (ref, alt) in (("C", "T"), ("G", "A"))


def evaluate(args):
    callable_genome = Regions(args.callable)
    callable_coding = Regions(args.callable_cds)

    counts = {"coding_snv": 0, "coding_indel": 0, "genome_snv": 0, "genome_indel": 0}
    rejected = {}
    genome_snvs = 0
    genome_ct = 0
    rows = []

    def reject(reason):
        rejected[reason] = rejected.get(reason, 0) + 1

    tumor_col = normal_col = None
    with open_text(args.vcf) as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            fields = line.rstrip("\n").split("\t")
            if line.startswith("#CHROM"):
                samples = fields[9:]
                for name in (args.tumor_id, args.normal_id):
                    if name not in samples:
                        sys.exit("sample '%s' not in VCF header (samples: %s)" % (name, ", ".join(samples)))
                tumor_col = 9 + samples.index(args.tumor_id)
                normal_col = 9 + samples.index(args.normal_id)
                continue
            if tumor_col is None:
                sys.exit("VCF has no #CHROM header line")

            chrom, pos, ref, alt, filt = fields[0], int(fields[1]), fields[3], fields[4], fields[6]
            if filt != "PASS":
                reject("not_pass")
                continue
            if "," in alt or alt in ("*", "."):
                reject("not_biallelic")
                continue

            fmt_keys = fields[8].split(":")
            t_vaf, t_alt, t_dp = sample_values(fmt_keys, fields[tumor_col])
            n_vaf, _, n_dp = sample_values(fmt_keys, fields[normal_col])
            if None in (t_vaf, t_alt, t_dp, n_vaf, n_dp):
                reject("missing_format")
                continue
            if t_dp < args.min_dp_tumor:
                reject("tumor_dp")
                continue
            if n_dp < args.min_dp_normal:
                reject("normal_dp")
                continue
            if t_alt < args.min_alt:
                reject("tumor_alt")
                continue
            if t_vaf < args.min_vaf:
                reject("tumor_vaf")
                continue
            if n_vaf >= args.max_normal_vaf:
                reject("normal_vaf")
                continue

            pos0 = pos - 1
            if not callable_genome.contains(chrom, pos0):
                reject("not_callable")
                continue

            vtype = variant_type(ref, alt)
            coding = callable_coding.contains(chrom, pos0)
            counts["genome_" + vtype] += 1
            if coding:
                counts["coding_" + vtype] += 1
            if vtype == "snv":
                genome_snvs += 1
                genome_ct += is_ct(ref, alt)

            rows.append([chrom, pos, ref, alt, vtype, int(coding),
                         round(t_vaf, 4), int(t_alt), int(t_dp), round(n_vaf, 4), int(n_dp)])

    if tumor_col is None:
        sys.exit("VCF has no #CHROM header line")

    n_coding = counts["coding_snv"] + counts["coding_indel"]
    n_genome = counts["genome_snv"] + counts["genome_indel"]
    result = {
        "tmb_coding": round(n_coding / callable_coding.mb, 2) if callable_coding.mb > 0 else None,
        "tmb_genome": round(n_genome / callable_genome.mb, 2) if callable_genome.mb > 0 else None,
        "n_coding_snv": counts["coding_snv"],
        "n_coding_indel": counts["coding_indel"],
        "n_genome_snv": counts["genome_snv"],
        "n_genome_indel": counts["genome_indel"],
        "callable_coding_mb": round(callable_coding.mb, 3),
        "callable_genome_mb": round(callable_genome.mb, 3),
        "ct_fraction": round(genome_ct / genome_snvs, 3) if genome_snvs else None,
        "rejected": rejected,
        "reason": None if callable_coding.mb > 0 else "no_callable",
    }
    return result, rows


def purity_fraction(value):
    """Purity as a fraction; values above 1 are taken as percent."""
    if value is None:
        return None
    return value / 100 if value > 1 else value


def flags(args, result):
    out = []
    purity = purity_fraction(args.purity)
    if purity is not None and purity < args.low_purity:
        out.append("low_purity")
    if args.ffpe:
        out.append("ffpe")
    if result.get("callable_coding_mb") is not None and (
        result["callable_coding_mb"] < args.min_callable_coding_mb
        or result["callable_genome_mb"] < args.min_callable_genome_mb
    ):
        out.append("low_callable")
    return out


def tumor_only_result():
    return {
        "tmb_coding": None, "tmb_genome": None,
        "n_coding_snv": None, "n_coding_indel": None, "n_genome_snv": None, "n_genome_indel": None,
        "callable_coding_mb": None, "callable_genome_mb": None,
        "ct_fraction": None, "rejected": {}, "reason": "tumor_only",
    }


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--vcf", required=True)
    p.add_argument("--id", required=True, help="case id (group)")
    p.add_argument("--tumor-id", required=True)
    p.add_argument("--normal-id")
    p.add_argument("--callable", help="callable regions BED (genome)")
    p.add_argument("--callable-cds", help="callable regions BED intersected with CDS")
    p.add_argument("--tumor-only", action="store_true", help="no matched normal: TMB not assessed")
    p.add_argument("--min-vaf", type=float, default=0.05)
    p.add_argument("--min-alt", type=int, default=4)
    p.add_argument("--min-dp-tumor", type=int, default=20)
    p.add_argument("--min-dp-normal", type=int, default=10)
    p.add_argument("--max-normal-vaf", type=float, default=0.02, help="normal VAF must be below this")
    p.add_argument("--purity", type=float, help="tumor purity, fraction or percent")
    p.add_argument("--low-purity", type=float, default=0.20)
    p.add_argument("--ffpe", action="store_true")
    p.add_argument("--min-callable-coding-mb", type=float, default=25.0)
    p.add_argument("--min-callable-genome-mb", type=float, default=2400.0)
    p.add_argument("--out-json", required=True)
    p.add_argument("--out-tsv", required=True)
    args = p.parse_args(argv)
    if not args.tumor_only and not (args.normal_id and args.callable and args.callable_cds):
        p.error("--normal-id, --callable and --callable-cds are required unless --tumor-only")
    return args


def main(argv=None):
    args = parse_args(argv)

    if args.tumor_only:
        result, rows = tumor_only_result(), []
    else:
        result, rows = evaluate(args)

    result["flags"] = flags(args, result)
    result["filters"] = {
        "min_vaf": args.min_vaf, "min_alt": args.min_alt,
        "min_dp_tumor": args.min_dp_tumor, "min_dp_normal": args.min_dp_normal,
        "max_normal_vaf": args.max_normal_vaf,
    }
    result["id"] = args.id
    result["tumor_id"] = args.tumor_id
    result["normal_id"] = args.normal_id
    result["version"] = "calculate_tmb.py " + __version__

    with open(args.out_json, "w") as fh:
        json.dump(result, fh, indent=2, sort_keys=True)
        fh.write("\n")
    with open(args.out_tsv, "w") as fh:
        fh.write("\t".join(TSV_COLUMNS) + "\n")
        for row in rows:
            fh.write("\t".join(str(x) for x in row) + "\n")


if __name__ == "__main__":
    main()
