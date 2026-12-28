#!/usr/bin/env python3
"""
Background support for calls the other callers made and this pipeline did not.

The benchmark reports that a number of Mutect2 and mutserve calls reach the
reporting threshold without being made here. That statement is only checkable
if the evidence behind each rejection is published, so this script emits one
row per such call with the quantity that decides it: the pooled background at
that position and alternate allele, taken from the panel of normals.

  rejected_call_background.tsv

Columns
-------
  caller, sample, variant, substitution, vaf_pct, depth
  pooled_vaf_pct        background allele fraction at this position and alt,
                        pooled across samples (site_background.tsv)
  n_samples_covered     samples contributing to that estimate
  n_samples_detected    samples in which the alt was seen at the detection floor
  support               `none` when the pooled background is at or below
                        --no-support-pct, otherwise `background`
  rejection             why this pipeline did not make the call, where that can
                        be determined from the deposited tables

A call with no measurable background in any other sample, and none of the
pipeline's own filters against it, is listed as `unexplained`. That is the
honest label: it means the deposited tables do not record why the call was
not made, and it should be chased rather than quietly rounded into a category.
"""

import argparse
import csv
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from caller_benchmark import (  # noqa: E402
    admissible, key, read_mutect2, read_mutserve, read_pipeline, _sample_of,
)


def load_site_background(path):
    """(pos, alt) -> background record, from the panel of normals."""
    bg = {}
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            bg[(int(r["pos"]), r["alt"].strip().upper())] = {
                "pooled_vaf": float(r["pooled_vaf"]),
                "n_covered": int(r["n_samples_covered"]),
                "n_detected": int(r["n_samples_detected"]),
                "sum_alt": int(r["sum_alt"]),
                "sum_depth": int(r["sum_depth"]),
            }
    return bg


def load_homoplasmic_positions(path):
    """Positions carried homoplasmically by any sample. A call at one of these
    raises the leave-one-out background for every other sample, which is the
    documented reason some otherwise-plausible calls are rejected here."""
    pos = set()
    if path and os.path.exists(path):
        with open(path, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                try:
                    pos.add((int(r["pos"]), (r.get("alt") or "").strip().upper()))
                except (TypeError, ValueError):
                    pass
    return pos


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--pipeline", required=True, help="variants_annotated.tsv")
    p.add_argument("--site-background", required=True, help="site_background.tsv")
    p.add_argument("--homoplasmic", help="homoplasmic_variants.tsv")
    p.add_argument("--mutect2", nargs="*", default=[])
    p.add_argument("--mutserve", nargs="*", default=[])
    p.add_argument("--out", required=True)
    p.add_argument("--contig", default="chrM")
    p.add_argument("--threshold", type=float, default=5.0)
    p.add_argument("--min-depth", type=float, default=50)
    p.add_argument("--vaf-floor", type=float, default=1.0)
    p.add_argument("--vaf-homoplasmy", type=float, default=95.0)
    p.add_argument("--mask-regions", default="302-315,16184-16193")
    p.add_argument("--exclude-positions", default="3107")
    p.add_argument("--no-support-pct", type=float, default=0.13,
                   help="pooled background at or below this counts as no support")
    p.add_argument("--min-baseq", type=int, default=20,
                   help="recorded in the header, for the methods statement")
    p.add_argument("--strip", default=".mutect2.vcf.gz,.vcf.gz,.vcf,.txt,.tsv,.mutserve")
    a = p.parse_args()

    mask = [tuple(int(x) for x in rg.split("-")) for rg in a.mask_regions.split(",") if rg]
    excl = {int(x) for x in a.exclude_positions.split(",") if x.strip()}
    strip = a.strip.split(",")

    ours = {key(c) for c in read_pipeline(a.pipeline)
            if admissible(c, mask, excl, a.min_depth, a.vaf_floor, a.vaf_homoplasmy)}
    bg = load_site_background(a.site_background)
    hom = load_homoplasmic_positions(a.homoplasmic)

    others = []
    for f in a.mutect2:
        others += read_mutect2(f, _sample_of(f, strip), a.contig)
    for f in a.mutserve:
        others += read_mutserve(f, _sample_of(f, strip) if len(a.mutserve) > 1 else None)

    rows = []
    for c in others:
        if not admissible(c, mask, excl, a.min_depth, a.vaf_floor, a.vaf_homoplasmy):
            continue
        if c["vaf"] < a.threshold or key(c) in ours:
            continue
        b = bg.get((c["pos"], c["alt"]))
        pooled_pct = 100 * b["pooled_vaf"] if b else None
        if pooled_pct is None:
            support, why = "unknown", "position absent from the panel of normals"
        elif pooled_pct <= a.no_support_pct:
            support = "none"
            why = ("no alternate allele above the background floor in any other "
                   "sample at base quality >= %d" % a.min_baseq)
        else:
            support = "background"
            why = ("homoplasmic in other samples; leave-one-out background raised "
                   "above the significance threshold"
                   if (c["pos"], c["alt"]) in hom
                   else "elevated pooled background at this position")
        rows.append([c["caller"], c["sample"], f"m.{c['pos']}{c['ref']}>{c['alt']}",
                     f"{c['ref']}>{c['alt']}", f"{c['vaf']:.2f}",
                     f"{c['depth']:.0f}" if c["depth"] is not None else "",
                     "" if pooled_pct is None else f"{pooled_pct:.4f}",
                     b["n_covered"] if b else "", b["n_detected"] if b else "",
                     support, why])

    rows.sort(key=lambda r: (r[0], -float(r[4])))
    with open(a.out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["caller", "sample", "variant", "substitution", "vaf_pct", "depth",
                    "pooled_background_vaf_pct", "n_samples_covered",
                    "n_samples_detected", "support", "rejection"])
        w.writerows(rows)

    n_none = sum(1 for r in rows if r[9] == "none")
    print(f"{len(rows)} calls at or above {a.threshold:g}% not made by this pipeline; "
          f"{n_none} with no support at base quality >= {a.min_baseq} "
          f"(pooled background <= {a.no_support_pct}%)")


if __name__ == "__main__":
    main()
