#!/usr/bin/env python3
"""
Benchmark the pipeline's calls against Mutect2 (mitochondria mode) and mutserve.

Reduces all three call sets to one common definition, then reports per-caller
summaries, a per-caller threshold sweep, and the per-call concordance.

  caller_summary.tsv       calls, Ti/Tv, T>A share and maxima per caller
  caller_threshold.tsv     per-caller sweep, with Ti/Tv intervals
  caller_concordance.tsv   one row per pipeline call, with each caller's verdict
  caller_sets.json         the set sizes a Venn diagram needs, and their totals

Defining the sets
-----------------
Three call sets intersect in seven regions, and almost every mistake in writing
this comparison up comes from quoting a count from one region while describing
another. The JSON therefore names every region explicitly and asserts that the
regions sum to each caller's total before writing. If an assertion fails the
run stops rather than emitting a table that does not add up.

Two counts are reported for the high-confidence comparison and they are NOT
interchangeable:

  calls_at_threshold   calls a caller itself made at or above the threshold
  sites_union          calls at sites where ANY caller reached the threshold,
                       counting a caller present if it made the call at the
                       floor (1%)

The second is what a Venn of "sites above 5%" must use, or the regions cannot
sum. It is normally the larger of the two, because a caller can be present at
a site on a sub-threshold call. Quote the first against a per-caller table and
the second against the Venn, and say which is which.
"""

import argparse
import csv
import gzip
import json
import os
import sys
from collections import defaultdict

# The container runs these from /opt/scripts and the repository runs them from
# code/; in both cases the shared helpers sit beside this file. Adding that
# directory explicitly keeps the import working under `python3 -P` and under
# PYTHONSAFEPATH, which otherwise drop the script's own directory.
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from substitution_spectrum import TRANSITIONS, titv_interval  # noqa: E402

BASES = "ACGT"
DEFAULT_THRESHOLDS = [1.0, 2.0, 3.0, 5.0, 7.0, 10.0]


# ---------------------------------------------------------------------------
# the common definition
# ---------------------------------------------------------------------------

def in_masked(pos, mask_regions):
    return any(lo <= pos <= hi for lo, hi in mask_regions)


def admissible(rec, mask_regions, exclude_positions, min_depth,
               vaf_floor, vaf_homoplasmy):
    """The single definition every caller is reduced to.

    Applied identically to all three callers; a caller is never given a filter
    the others do not get. `exclude_positions` holds single positions dropped
    by name -- the rCRS placeholder at m.3107 by default, since no caller can
    report a meaningful reference base there.
    """
    if rec["ref"] not in BASES or rec["alt"] not in BASES:
        return False                                   # SNVs only
    if not rec["pass_filter"]:
        return False
    if rec["depth"] is not None and rec["depth"] < min_depth:
        return False
    if not (vaf_floor <= rec["vaf"] < vaf_homoplasmy):
        return False
    if in_masked(rec["pos"], mask_regions):
        return False
    if rec["pos"] in exclude_positions:
        return False
    return True


def key(rec):
    """Calls match on sample, position and alternate allele."""
    return (rec["sample"], rec["pos"], rec["alt"])


# ---------------------------------------------------------------------------
# readers
# ---------------------------------------------------------------------------

def _open(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, newline="")


def read_pipeline(path):
    """variants_annotated.tsv from this pipeline. These calls have already
    passed the pipeline's own filters, so pass_filter is True by construction;
    the common definition is still applied so that every caller meets the same
    depth and allele-fraction bounds."""
    out = []
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            body = r["variant"].split(".", 1)[1]
            out.append({"caller": "Present workflow", "sample": r["sample"],
                        "pos": int(body[:-3]), "ref": body[-3], "alt": body[-1],
                        "vaf": float(r["vaf_pct"]), "depth": float(r["depth"]),
                        "pass_filter": True})
    return out


def read_mutect2(path, sample, contig):
    """Mutect2 mitochondria-mode VCF. Allele fraction is taken from the AF
    field of the FORMAT column, and depth from DP; both are per-alt, so a
    multi-allelic record contributes one row per alternate allele."""
    out = []
    with _open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 10 or f[0] != contig:
                continue
            fmt = f[8].split(":")
            val = f[9].split(":")
            d = dict(zip(fmt, val))
            afs = d.get("AF", "").split(",")
            dp = d.get("DP")
            for i, alt in enumerate(f[4].split(",")):
                try:
                    vaf = float(afs[i]) * 100
                except (IndexError, ValueError):
                    continue
                out.append({"caller": "Mutect2", "sample": sample,
                            "pos": int(f[1]), "ref": f[3], "alt": alt, "vaf": vaf,
                            "depth": float(dp) if dp and dp.isdigit() else None,
                            "pass_filter": f[6] in ("PASS", ".")})
    return out


def read_mutserve(path, sample=None):
    """mutserve variants.txt. One row per variant; the sample column is used
    when present so that a single cohort-wide file can be read."""
    out = []
    with _open(path) as fh:
        rdr = csv.DictReader(fh, delimiter="\t")
        low = {c.lower(): c for c in (rdr.fieldnames or [])}

        def col(*names):
            for n in names:
                if n in low:
                    return low[n]
            return None

        c_id, c_pos = col("id", "sample"), col("pos", "position")
        c_ref, c_alt = col("ref", "reference"), col("variant", "alt")
        c_vaf = col("variantlevel", "level", "vaf", "heteroplasmy")
        c_dp = col("coverage", "depth", "dp")
        c_filt = col("filter", "status")
        for r in rdr:
            try:
                vaf = float(r[c_vaf])
            except (TypeError, ValueError, KeyError):
                continue
            if vaf <= 1.0:                       # mutserve reports a fraction
                vaf *= 100
            dp = r.get(c_dp) if c_dp else None
            filt = (r.get(c_filt) or "PASS") if c_filt else "PASS"
            out.append({"caller": "mutserve",
                        "sample": sample or (r.get(c_id) or "").strip(),
                        "pos": int(r[c_pos]), "ref": (r[c_ref] or "").strip().upper(),
                        "alt": (r[c_alt] or "").strip().upper(), "vaf": vaf,
                        "depth": float(dp) if dp not in (None, "", "NA") else None,
                        "pass_filter": str(filt).upper() in ("PASS", "1", "TRUE", "")})
    return out


def _sample_of(path, strip):
    name = os.path.basename(path)
    for s in strip:
        name = name.replace(s, "")
    return name


# ---------------------------------------------------------------------------
# summaries
# ---------------------------------------------------------------------------

def summarise(calls):
    ti = sum(c["ref"] + ">" + c["alt"] in TRANSITIONS for c in calls)
    tv = len(calls) - ti
    ta = [c for c in calls if c["ref"] + ">" + c["alt"] == "T>A"]
    point, lo, hi = titv_interval(ti, tv)
    return {"calls": len(calls), "samples": len({c["sample"] for c in calls}),
            "transitions": ti, "transversions": tv,
            "titv": point, "titv_lo": lo, "titv_hi": hi,
            "ta_calls": len(ta),
            "ta_pct": 100 * len(ta) / len(calls) if calls else None,
            "ta_max_vaf": max((c["vaf"] for c in ta), default=None),
            "max_vaf": max((c["vaf"] for c in calls), default=None),
            "ct_calls": sum(c["ref"] + ">" + c["alt"] == "C>T" for c in calls)}


def region_counts(sets, names):
    """Every region of a three-way Venn, keyed by which callers are present."""
    universe = set().union(*sets.values())
    out = {}
    for k in universe:
        present = tuple(n for n in names if k in sets[n])
        out.setdefault(present, []).append(k)
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--pipeline", required=True, help="variants_annotated.tsv")
    p.add_argument("--mutect2", nargs="*", default=[], help="per-sample VCFs")
    p.add_argument("--mutserve", nargs="*", default=[], help="mutserve variant tables")
    p.add_argument("--outdir", required=True)
    p.add_argument("--contig", default="chrM")
    p.add_argument("--min-depth", type=float, default=50)
    p.add_argument("--vaf-floor", type=float, default=1.0, help="percent")
    p.add_argument("--vaf-homoplasmy", type=float, default=95.0, help="percent")
    p.add_argument("--threshold", type=float, default=5.0,
                   help="percent; the high-confidence comparison threshold")
    p.add_argument("--thresholds", default=",".join(str(t) for t in DEFAULT_THRESHOLDS))
    p.add_argument("--mask-regions", default="302-315,16184-16193")
    p.add_argument("--exclude-positions", default="3107",
                   help="comma-separated positions dropped for every caller")
    p.add_argument("--strip", default=".mutect2.vcf.gz,.vcf.gz,.vcf,.txt,.tsv,.mutserve")
    a = p.parse_args()

    os.makedirs(a.outdir, exist_ok=True)
    mask = [tuple(int(x) for x in rg.split("-")) for rg in a.mask_regions.split(",") if rg]
    excl = {int(x) for x in a.exclude_positions.split(",") if x.strip()}
    strip = a.strip.split(",")
    thresholds = [float(x) for x in a.thresholds.split(",")]

    raw = {"Present workflow": read_pipeline(a.pipeline), "Mutect2": [], "mutserve": []}
    for f in a.mutect2:
        raw["Mutect2"] += read_mutect2(f, _sample_of(f, strip), a.contig)
    for f in a.mutserve:
        raw["mutserve"] += read_mutserve(f, _sample_of(f, strip) if len(a.mutserve) > 1 else None)

    names = ["Present workflow", "Mutect2", "mutserve"]
    kept = {n: [c for c in raw[n]
                if admissible(c, mask, excl, a.min_depth, a.vaf_floor, a.vaf_homoplasmy)]
            for n in names}
    for n in names:
        print(f"{n}: {len(raw[n])} raw -> {len(kept[n])} under the common definition")

    by_key = {n: {key(c): c for c in kept[n]} for n in names}
    sets = {n: set(by_key[n]) for n in names}
    pipe = sets["Present workflow"]

    # --- per-caller summary -------------------------------------------------
    with open(os.path.join(a.outdir, "caller_summary.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["caller", "calls", "samples_with_calls", "titv", "titv_ci_lo",
                    "titv_ci_hi", "ta_calls", "ta_pct_of_calls", "ct_calls",
                    "max_ta_vaf_pct", "max_vaf_pct",
                    f"calls_at_{a.threshold:g}pct", "calls_not_in_pipeline",
                    f"calls_not_in_pipeline_at_{a.threshold:g}pct"])
        for n in names:
            s = summarise(kept[n])
            at = [c for c in kept[n] if c["vaf"] >= a.threshold]
            notin = [c for c in kept[n] if key(c) not in pipe] if n != "Present workflow" else []
            f2 = lambda v: "" if v is None else f"{v:.2f}"
            w.writerow([n, s["calls"], s["samples"], f2(s["titv"]), f2(s["titv_lo"]),
                        f2(s["titv_hi"]), s["ta_calls"], f2(s["ta_pct"]), s["ct_calls"],
                        f2(s["ta_max_vaf"]), f2(s["max_vaf"]), len(at),
                        len(notin) if n != "Present workflow" else "",
                        len([c for c in notin if c["vaf"] >= a.threshold])
                        if n != "Present workflow" else ""])

    # --- per-caller threshold sweep ----------------------------------------
    with open(os.path.join(a.outdir, "caller_threshold.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["caller", "min_vaf_pct", "calls", "transitions", "transversions",
                    "titv", "titv_ci_lo", "titv_ci_hi", "ta_calls"])
        for n in names:
            for t in thresholds:
                s = summarise([c for c in kept[n] if c["vaf"] >= t])
                f2 = lambda v: "" if v is None else f"{v:.2f}"
                w.writerow([n, f"{t:g}", s["calls"], s["transitions"], s["transversions"],
                            f2(s["titv"]), f2(s["titv_lo"]), f2(s["titv_hi"]), s["ta_calls"]])

    # --- per-call concordance ----------------------------------------------
    with open(os.path.join(a.outdir, "caller_concordance.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["sample", "variant", "substitution", "vaf_pipeline_pct", "depth",
                    "vaf_mutect2_pct", "called_by_mutect2", "vaf_mutserve_pct",
                    "called_by_mutserve", "called_by_all_three"])
        for k in sorted(pipe, key=lambda z: (z[0], z[1])):
            c = by_key["Present workflow"][k]
            m = by_key["Mutect2"].get(k)
            s = by_key["mutserve"].get(k)
            w.writerow([c["sample"], f"m.{c['pos']}{c['ref']}>{c['alt']}",
                        f"{c['ref']}>{c['alt']}", f"{c['vaf']:.2f}", f"{c['depth']:.0f}",
                        f"{m['vaf']:.2f}" if m else "-", "Yes" if m else "No",
                        f"{s['vaf']:.2f}" if s else "-", "Yes" if s else "No",
                        "Yes" if (m and s) else ""])

    # --- set sizes, with the totals asserted -------------------------------
    def venn(sel):
        regions = region_counts({n: sel[n] for n in names}, names)
        out = {"|".join(k) if k else "(none)": len(v) for k, v in regions.items()}
        for n in names:                      # the regions must sum to the total
            total = sum(len(v) for k, v in regions.items() if n in k)
            assert total == len(sel[n]), f"{n}: regions sum to {total}, set holds {len(sel[n])}"
            out[f"TOTAL {n}"] = len(sel[n])
        return out

    hi_sets = {n: {k for k in sets[n] if by_key[n][k]["vaf"] >= a.threshold} for n in names}
    # Union-of-sites: a caller counts at a site another caller carried over the
    # threshold, provided it made the call at the floor. Without this the
    # regions of the high-confidence Venn do not sum to the caller totals.
    hi_union_keys = set().union(*hi_sets.values())
    hi_union = {n: {k for k in sets[n] if k in hi_union_keys} for n in names}

    out = {
        "common_definition": {
            "min_depth": a.min_depth, "vaf_floor_pct": a.vaf_floor,
            "vaf_homoplasmy_pct": a.vaf_homoplasmy, "masked_regions": mask,
            "excluded_positions": sorted(excl), "match_on": "sample, position, alternate allele",
        },
        "all_calls": venn(sets),
        f"calls_at_{a.threshold:g}pct": venn(hi_sets),
        f"sites_union_at_{a.threshold:g}pct": venn(hi_union),
        "transitions_among_shared": {
            "all_calls": sum(1 for k in sets["Present workflow"] & sets["Mutect2"] & sets["mutserve"]
                             if by_key["Present workflow"][k]["ref"] + ">" +
                             by_key["Present workflow"][k]["alt"] in TRANSITIONS),
            f"at_{a.threshold:g}pct": sum(
                1 for k in hi_sets["Present workflow"] & hi_sets["Mutect2"] & hi_sets["mutserve"]
                if by_key["Present workflow"][k]["ref"] + ">" +
                by_key["Present workflow"][k]["alt"] in TRANSITIONS),
        },
    }

    # Median absolute allele-fraction difference, over shared calls only, at
    # each scope. Reported per scope because the two differ and have been
    # confused before.
    def agreement(sel):
        res = {}
        for n in ("Mutect2", "mutserve"):
            d = sorted(abs(by_key["Present workflow"][k]["vaf"] - by_key[n][k]["vaf"])
                       for k in sel["Present workflow"] & sel[n])
            if d:
                m = len(d)
                res[n] = {"n": m,
                          "median_abs_diff_pp": d[m // 2] if m % 2
                          else (d[m // 2 - 1] + d[m // 2]) / 2,
                          "max_abs_diff_pp": d[-1]}
        return res

    out["allele_fraction_agreement"] = {"all_calls": agreement(sets),
                                        f"at_{a.threshold:g}pct": agreement(hi_sets)}

    with open(os.path.join(a.outdir, "caller_sets.json"), "w") as fh:
        json.dump(out, fh, indent=2)

    a3 = out["all_calls"].get("Present workflow|Mutect2|mutserve", 0)
    h3 = out[f"calls_at_{a.threshold:g}pct"].get("Present workflow|Mutect2|mutserve", 0)
    print(f"all calls: {a3} shared by all three; "
          f"at {a.threshold:g}%: {h3} shared by all three")


if __name__ == "__main__":
    main()
