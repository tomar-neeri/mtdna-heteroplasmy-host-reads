#!/usr/bin/env python3
"""
Substitution spectrum, allele-fraction threshold sweep and detection limit.

Produces the cohort-level numbers behind the detection-limit section:

  error_model_table.tsv    per-substitution-class error rates (fitted model)
  threshold_sweep.tsv      calls, Ti/Tv and T>A count at each minimum VAF,
                           with an exact binomial interval on Ti/Tv
  spectrum_vs_gnomad.tsv   observed vs gnomAD class proportions, chi-square
  detection_limit.json     statistical limit, T>A ceiling, selected threshold

Why the interval matters
------------------------
Above the chosen threshold only a handful of calls remain, so a bare Ti/Tv
point estimate moves by ~0.3 when a single transversion is added or removed.
Reporting the ratio without an interval invites a reader to rank thresholds
(or callers) on differences that one variant would reverse. The threshold is
therefore selected as the LOWEST at which the interval covers the gnomAD
expectation, which is a statement the interval supports, rather than as the
point where the curve looks flat.

Note on circularity
-------------------
The threshold is selected on Ti/Tv, which is an external expectation derived
from gnomAD. It is deliberately NOT selected on the maximum T>A allele
fraction: picking the threshold at the T>A ceiling and then reporting that
T>A vanishes above it would assume what it sets out to show. The T>A ceiling
is reported here as an observation, not as the selection criterion.
"""

import argparse
import csv
import json
import math
import os
from collections import Counter

BASES = "ACGT"
# All twelve single-nucleotide substitution classes, in a fixed order so that
# the table is comparable between runs and between cohorts.
ALL_SUBS = [f"{r}>{a}" for r in BASES for a in BASES if r != a]
TRANSITIONS = {"A>G", "G>A", "C>T", "T>C"}

# gnomAD v3.1 chrM class proportions are read from the gnomAD table when one is
# supplied. This is the published summary ratio, used only when it is not.
GNOMAD_TITV_DEFAULT = 3.51

DEFAULT_THRESHOLDS = [1.0, 2.0, 3.0, 5.0, 7.0, 10.0]


# ---------------------------------------------------------------------------
# statistics
# ---------------------------------------------------------------------------

def _beta_ppf(q, a, b):
    """Inverse regularised incomplete beta, by bisection.

    Implemented here rather than taken from scipy so that this script runs in
    the pinned container without pulling scipy into the figure environment.
    Agreement with scipy.stats.beta.ppf is better than 1e-9 over the range
    used for these intervals.
    """
    if a <= 0:
        return 0.0
    if b <= 0:
        return 1.0
    lo, hi = 0.0, 1.0
    for _ in range(200):
        mid = (lo + hi) / 2
        if _betainc(a, b, mid) < q:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def _betainc(a, b, x):
    """Regularised incomplete beta function I_x(a, b) by continued fraction."""
    if x <= 0:
        return 0.0
    if x >= 1:
        return 1.0
    lbeta = math.lgamma(a) + math.lgamma(b) - math.lgamma(a + b)
    front = math.exp(math.log(x) * a + math.log(1 - x) * b - lbeta)
    if x < (a + 1) / (a + b + 2):
        return front * _cf(a, b, x) / a
    return 1.0 - math.exp(math.log(1 - x) * b + math.log(x) * a - lbeta) * _cf(b, a, 1 - x) / b


def _cf(a, b, x, itmax=300, eps=1e-14):
    """Lentz's algorithm for the continued fraction of the incomplete beta."""
    tiny = 1e-300
    c, d = 1.0, 1.0 - (a + b) * x / (a + 1)
    if abs(d) < tiny:
        d = tiny
    d = 1.0 / d
    h = d
    for m in range(1, itmax + 1):
        m2 = 2 * m
        num = m * (b - m) * x / ((a + m2 - 1) * (a + m2))
        d = 1.0 + num * d
        if abs(d) < tiny:
            d = tiny
        c = 1.0 + num / c
        if abs(c) < tiny:
            c = tiny
        d = 1.0 / d
        h *= d * c
        num = -(a + m) * (a + b + m) * x / ((a + m2) * (a + m2 + 1))
        d = 1.0 + num * d
        if abs(d) < tiny:
            d = tiny
        c = 1.0 + num / c
        if abs(c) < tiny:
            c = tiny
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < eps:
            break
    return h


def titv_interval(ti, tv, conf=0.95):
    """Exact (Clopper-Pearson) interval on the transition fraction, mapped to
    the Ti/Tv ratio by p/(1-p). Returns (point, lo, hi); hi is None when every
    call is a transition, where the ratio is unbounded above."""
    n = ti + tv
    if n == 0:
        return None, None, None
    a = (1 - conf) / 2
    p_lo = _beta_ppf(a, ti, n - ti + 1) if ti > 0 else 0.0
    p_hi = _beta_ppf(1 - a, ti + 1, n - ti) if ti < n else 1.0
    ratio = (lambda p: p / (1 - p) if p < 1 else None)
    point = ti / tv if tv else None
    return point, ratio(p_lo), ratio(p_hi)


def chisquare(observed, expected):
    """Pearson chi-square with its p-value, using the regularised upper
    incomplete gamma. Classes with zero expectation are dropped and the number
    dropped is returned, since they carry no information and would divide by
    zero."""
    pairs = [(o, e) for o, e in zip(observed, expected) if e > 0]
    stat = sum((o - e) ** 2 / e for o, e in pairs)
    df = len(pairs) - 1
    return stat, df, _gammaincc(df / 2, stat / 2), len(observed) - len(pairs)


def _gammaincc(s, x, itmax=500, eps=1e-14):
    """Regularised upper incomplete gamma Q(s, x)."""
    if x <= 0:
        return 1.0
    if s <= 0:
        return 0.0
    if x < s + 1:                                  # series for P, then Q = 1-P
        term = 1.0 / s
        total = term
        n = s
        for _ in range(itmax):
            n += 1
            term *= x / n
            total += term
            if abs(term) < abs(total) * eps:
                break
        return 1.0 - total * math.exp(-x + s * math.log(x) - math.lgamma(s))
    tiny = 1e-300                                   # continued fraction for Q
    b = x + 1 - s
    c = 1 / tiny
    d = 1 / b if b else 1 / tiny
    h = d
    for i in range(1, itmax + 1):
        an = -i * (i - s)
        b += 2
        d = an * d + b
        if abs(d) < tiny:
            d = tiny
        c = b + an / c
        if abs(c) < tiny:
            c = tiny
        d = 1 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < eps:
            break
    return h * math.exp(-x + s * math.log(x) - math.lgamma(s))


# ---------------------------------------------------------------------------
# inputs
# ---------------------------------------------------------------------------

def read_calls(path):
    """Heteroplasmic calls from variants_annotated.tsv.

    `variant` is of the form m.<pos><ref>><alt>; the substitution class is
    derived from it rather than from a separate column so that the class and
    the printed variant can never disagree.
    """
    out = []
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            v = r["variant"]
            try:
                body = v.split(".", 1)[1]
                ref, alt = body[-3], body[-1]
                pos = int(body[:-3])
            except (IndexError, ValueError):
                raise SystemExit(f"cannot parse variant field: {v!r}")
            out.append({
                "sample": r["sample"],
                "variant": v,
                "pos": pos,
                "sub": f"{ref}>{alt}",
                "vaf": float(r["vaf_pct"]),
                "depth": float(r["depth"]),
                "lineage_position": r.get("lineage_position", ""),
                "gnomad_filters": r.get("gnomad_filters", ""),
            })
    return out


def gnomad_class_proportions(path):
    """Class proportions of gnomAD chrM SNVs, for the expected spectrum."""
    if not path or not os.path.exists(path):
        return None
    counts = Counter()
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            ref = (r.get("ref") or r.get("REF") or "").upper()
            alt = (r.get("alt") or r.get("ALT") or "").upper()
            if len(ref) == 1 and len(alt) == 1 and ref in BASES and alt in BASES and ref != alt:
                counts[f"{ref}>{alt}"] += 1
    total = sum(counts.values())
    if not total:
        return None
    return {s: counts[s] / total for s in ALL_SUBS}


# ---------------------------------------------------------------------------
# outputs
# ---------------------------------------------------------------------------

def write_error_model_table(model_path, out_path):
    with open(model_path) as fh:
        model = json.load(fh)
    glob_ = model["global"]
    rows = []
    for sub, m in model.get("by_substitution", {}).items():
        rows.append([
            sub,
            "Transition" if sub in TRANSITIONS else "Transversion",
            f"{m['alpha']:.3f}", f"{m['beta']:.3f}",
            f"{m['mean_error']:.3e}", f"{m['phred_equivalent']:.1f}",
            m["n_background"],
            f"{m['mean_error'] / glob_['mean_error']:.2f}",
        ])
    # Highest error rate first: the ordering is the point of the table.
    rows.sort(key=lambda r: -float(r[4]))
    rows.append(["Global (all classes)", "-", f"{glob_['alpha']:.3f}",
                 f"{glob_['beta']:.3f}", f"{glob_['mean_error']:.3e}",
                 f"{glob_['phred_equivalent']:.1f}", glob_["n_background"], "1.00"])
    with open(out_path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["substitution", "class", "alpha", "beta", "mean_error_rate",
                    "phred_q", "background_observations", "ratio_to_global"])
        w.writerows(rows)
    return model


def sweep(calls, thresholds):
    rows = []
    for t in thresholds:
        sub = [c for c in calls if c["vaf"] >= t]
        ti = sum(c["sub"] in TRANSITIONS for c in sub)
        tv = len(sub) - ti
        point, lo, hi = titv_interval(ti, tv)
        rows.append({
            "min_vaf_pct": t, "calls": len(sub), "transitions": ti,
            "transversions": tv, "titv": point, "titv_lo": lo, "titv_hi": hi,
            "ta_calls": sum(c["sub"] == "T>A" for c in sub),
        })
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--calls", required=True, help="variants_annotated.tsv")
    p.add_argument("--model", required=True, help="error_model.json")
    p.add_argument("--coverage", help="coverage_metrics.tsv, for the statistical limit")
    p.add_argument("--gnomad", help="gnomAD chrM table, for the expected spectrum")
    p.add_argument("--outdir", required=True)
    p.add_argument("--thresholds", default=",".join(str(t) for t in DEFAULT_THRESHOLDS))
    p.add_argument("--min-alt-reads", type=int, default=4)
    p.add_argument("--conf", type=float, default=0.95)
    a = p.parse_args()

    os.makedirs(a.outdir, exist_ok=True)
    calls = read_calls(a.calls)
    if not calls:
        raise SystemExit(f"no calls in {a.calls}")
    thresholds = [float(x) for x in a.thresholds.split(",")]

    write_error_model_table(a.model, os.path.join(a.outdir, "error_model_table.tsv"))

    # --- threshold sweep ---------------------------------------------------
    rows = sweep(calls, thresholds)
    with open(os.path.join(a.outdir, "threshold_sweep.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["min_vaf_pct", "calls", "transitions", "transversions",
                    "titv", "titv_ci_lo", "titv_ci_hi", "ta_calls"])
        for r in rows:
            fmt = lambda v: "" if v is None else f"{v:.2f}"
            w.writerow([f"{r['min_vaf_pct']:g}", r["calls"], r["transitions"],
                        r["transversions"], fmt(r["titv"]), fmt(r["titv_lo"]),
                        fmt(r["titv_hi"]), r["ta_calls"]])

    # --- observed vs gnomAD spectrum --------------------------------------
    props = gnomad_class_proportions(a.gnomad)
    obs = Counter(c["sub"] for c in calls)
    n = len(calls)
    gnomad_titv = GNOMAD_TITV_DEFAULT
    if props:
        gti = sum(props[s] for s in ALL_SUBS if s in TRANSITIONS)
        gnomad_titv = gti / (1 - gti) if gti < 1 else None
        observed = [obs[s] for s in ALL_SUBS]
        expected = [props[s] * n for s in ALL_SUBS]
        stat, df, pval, dropped = chisquare(observed, expected)
        with open(os.path.join(a.outdir, "spectrum_vs_gnomad.tsv"), "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["substitution", "class", "observed", "observed_pct",
                        "gnomad_pct", "expected_n"])
            for s in ALL_SUBS:
                w.writerow([s, "Transition" if s in TRANSITIONS else "Transversion",
                            obs[s], f"{100 * obs[s] / n:.2f}",
                            f"{100 * props[s]:.2f}", f"{props[s] * n:.2f}"])
            w.writerow([])
            w.writerow(["chi_square", f"{stat:.2f}", "df", df, "p",
                        f"{pval:.3e}", "classes_without_expectation", dropped])

    # --- detection limit ---------------------------------------------------
    ta = [c["vaf"] for c in calls if c["sub"] == "T>A"]
    # The threshold is the lowest whose Ti/Tv interval covers the gnomAD
    # expectation. See the module docstring for why not the T>A ceiling.
    selected = None
    for r in rows:
        lo, hi = r["titv_lo"], r["titv_hi"]
        if lo is None or gnomad_titv is None:
            continue
        if lo <= gnomad_titv and (hi is None or gnomad_titv <= hi):
            selected = r["min_vaf_pct"]
            break

    stat_limit = None
    if a.coverage and os.path.exists(a.coverage):
        # Depth required for min_alt_reads at allele fraction f is 4/f, so the
        # limit at a given depth is min_alt_reads/depth. The cohort figure uses
        # the median of the per-sample MEDIAN depths: a per-position claim needs
        # the per-position statistic, not the median of per-sample means.
        depths = []
        with open(a.coverage, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                key = "median_depth" if "median_depth" in r else "mean_depth"
                try:
                    depths.append(float(r[key]))
                except (TypeError, ValueError):
                    pass
        if depths:
            depths.sort()
            m = len(depths)
            med = depths[m // 2] if m % 2 else (depths[m // 2 - 1] + depths[m // 2]) / 2
            stat_limit = {"depth_statistic": key, "cohort_median_depth": med,
                          "min_alt_reads": a.min_alt_reads,
                          "limit_pct": 100 * a.min_alt_reads / med}

    summary = {
        "n_calls": n,
        "titv_all_calls": rows[0]["titv"],
        "gnomad_titv": gnomad_titv,
        "ta_calls": len(ta),
        "ta_pct_of_calls": 100 * len(ta) / n,
        "ta_max_vaf_pct": max(ta) if ta else None,
        "selected_threshold_pct": selected,
        "selection_criterion": "lowest threshold whose exact binomial Ti/Tv "
                               "interval covers the gnomAD expectation",
        "statistical_limit": stat_limit,
        "thresholds": rows,
    }
    with open(os.path.join(a.outdir, "detection_limit.json"), "w") as fh:
        json.dump(summary, fh, indent=2)

    print(f"calls {n}  Ti/Tv {rows[0]['titv']:.2f}  "
          f"T>A {len(ta)} ({100 * len(ta) / n:.1f}%)  max T>A "
          f"{max(ta) if ta else float('nan'):.2f}%  selected threshold {selected}%")


if __name__ == "__main__":
    main()
