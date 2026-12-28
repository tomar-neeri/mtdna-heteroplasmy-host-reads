#!/usr/bin/env python3
"""
Compare two runs that differ only in the pileup base-quality floor.

Emits one table with the quantities a reviewer will ask about, side by side:
per-class error rates, depth, the statistical limit that follows from it, the
threshold sweep, and the calls gained or lost.

What the comparison is for
--------------------------
The pileup floor admits bases the sequencer itself rates worse than the error
rate fitted from them. If the fitted T>A excess is just that marginal-quality
tail, raising the floor should pull T>A back toward the other classes and
flatten the spread. If the excess is specific to the chemistry, the spread
survives. The `ratio_to_global` column is where to look: it is the spread, and
it is what distinguishes the two explanations.

Depth falls when the floor rises, so the statistical limit rises with it. Both
are reported, because a smaller call set at a higher floor is not by itself
evidence of anything.
"""

import argparse
import csv
import json
import os


def read_tsv(path):
    if not os.path.exists(path):
        return []
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_json(path):
    return json.load(open(path)) if os.path.exists(path) else {}


def f(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def delta(a, b):
    if a is None or b is None:
        return ""
    return f"{b - a:+.3g}"


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--base", required=True, help="summary dir of the reference run")
    p.add_argument("--alt", required=True, help="summary dir of the comparison run")
    p.add_argument("--base-label", default="base")
    p.add_argument("--alt-label", default="alt")
    p.add_argument("--out", required=True)
    a = p.parse_args()

    rows = []

    # --- per-class error rates --------------------------------------------
    em_b = {r["substitution"]: r for r in read_tsv(os.path.join(a.base, "error_model_table.tsv"))}
    em_a = {r["substitution"]: r for r in read_tsv(os.path.join(a.alt, "error_model_table.tsv"))}
    for sub in em_b:
        if sub not in em_a:
            continue
        for field in ("phred_q", "ratio_to_global", "background_observations"):
            x, y = f(em_b[sub][field]), f(em_a[sub][field])
            rows.append([f"error model: {sub}", field, em_b[sub][field],
                         em_a[sub][field], delta(x, y)])

    # --- depth and the limit that follows ---------------------------------
    cov_b = read_tsv(os.path.join(a.base, "coverage_metrics.tsv"))
    cov_a = read_tsv(os.path.join(a.alt, "coverage_metrics.tsv"))

    def med(rows_, key):
        v = sorted(x for x in (f(r.get(key)) for r in rows_) if x is not None)
        if not v:
            return None
        n = len(v)
        return v[n // 2] if n % 2 else (v[n // 2 - 1] + v[n // 2]) / 2

    for key in ("median_depth", "mean_depth"):
        x, y = med(cov_b, key), med(cov_a, key)
        if x is None or y is None:
            continue
        rows.append([f"coverage: cohort median of per-sample {key}", "depth",
                     f"{x:.1f}", f"{y:.1f}", delta(x, y)])
        if key == "median_depth":
            lx, ly = 400 / x, 400 / y        # 4 alternate reads, as a percentage
            rows.append(["coverage: statistical limit", "percent",
                         f"{lx:.2f}", f"{ly:.2f}", delta(lx, ly)])

    # --- threshold sweep ---------------------------------------------------
    sw_b = {r["min_vaf_pct"]: r for r in read_tsv(os.path.join(a.base, "threshold_sweep.tsv"))}
    sw_a = {r["min_vaf_pct"]: r for r in read_tsv(os.path.join(a.alt, "threshold_sweep.tsv"))}
    for t in sw_b:
        if t not in sw_a:
            continue
        for field in ("calls", "titv", "ta_calls"):
            x, y = f(sw_b[t][field]), f(sw_a[t][field])
            rows.append([f"sweep: >={t}%", field, sw_b[t][field], sw_a[t][field], delta(x, y)])

    # --- calls gained and lost --------------------------------------------
    key = lambda r: (r["sample"], r["variant"])
    cb = {key(r): r for r in read_tsv(os.path.join(a.base, "variants_annotated.tsv"))}
    ca = {key(r): r for r in read_tsv(os.path.join(a.alt, "variants_annotated.tsv"))}
    if cb or ca:
        rows.append(["calls: total", "n", len(cb), len(ca), delta(len(cb), len(ca))])
        rows.append(["calls: retained in both", "n", len(set(cb) & set(ca)), "", ""])
        rows.append(["calls: lost at the higher floor", "n", len(set(cb) - set(ca)), "", ""])
        rows.append(["calls: gained at the higher floor", "n", len(set(ca) - set(cb)), "", ""])

    with open(a.out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["quantity", "field", a.base_label, a.alt_label, "change"])
        w.writerows(rows)

    # --- the line that decides it -----------------------------------------
    ta_b, ta_a = em_b.get("T>A"), em_a.get("T>A")
    if ta_b and ta_a:
        rb, ra = f(ta_b["ratio_to_global"]), f(ta_a["ratio_to_global"])
        print(f"T>A rate relative to the global rate: "
              f"{a.base_label} {rb:.2f}x -> {a.alt_label} {ra:.2f}x")
        if ra is not None and rb is not None:
            if ra >= rb * 0.75:
                print("  the excess survives the higher floor: it is not the "
                      "marginal-quality tail")
            else:
                print("  the excess falls substantially: a large part of it was "
                      "marginal-quality bases; consider adopting the higher floor "
                      "and refitting throughout")
    print(f"\n{len(rows)} comparisons -> {a.out}")


if __name__ == "__main__":
    main()
