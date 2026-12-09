#!/usr/bin/env python3
"""Collect the per-case biomarker results into one <group>.bio.json.

Output:  {"id": <group>, "tmb": <content of calculate_tmb.py's JSON>}

Only TMB exists so far. --msi_s, --msi_p and --hrd are accepted so BIOMARKERS_TO_JSON can pass them
once MSI and HRD are built, but they are not read yet (a warning is printed).
"""

import argparse
import json
import sys

__version__ = "1.0"


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--id", required=True, help="case id (group)")
    p.add_argument("--out", required=True)
    p.add_argument("--tmb", help="JSON from calculate_tmb.py")
    p.add_argument("--msi_s", help="MSI single-sample result (not used yet)")
    p.add_argument("--msi_p", help="MSI paired result (not used yet)")
    p.add_argument("--hrd", help="HRD result (not used yet)")
    return p.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    result = {"id": args.id, "version": "aggregate_biomarkers.py " + __version__}

    if args.tmb:
        with open(args.tmb) as fh:
            result["tmb"] = json.load(fh)

    for name in ("msi_s", "msi_p", "hrd"):
        if getattr(args, name):
            sys.stderr.write("warning: --%s given but not supported yet; ignored\n" % name)

    with open(args.out, "w") as fh:
        json.dump(result, fh, indent=2, sort_keys=True)
        fh.write("\n")


if __name__ == "__main__":
    main()
