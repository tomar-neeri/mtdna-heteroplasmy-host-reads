#!/usr/bin/env python3
"""
Draw the detection-limit and caller-benchmark figures from pipeline outputs.

  Figure5_detection_limit.pdf   allele fraction by substitution class;
                                Ti/Tv against threshold with intervals;
                                calls retained
  FigureS2_caller_benchmark.pdf per-caller Ti/Tv and T>A retention with
                                intervals; the two concordance Venns

Every number drawn comes from a file written by an earlier rule. Nothing is
recomputed here and nothing is typed in, so a figure cannot drift away from
the table it illustrates.

Two drawing decisions are deliberate and are documented rather than left to be
rediscovered:

  Intervals, not points. Above the threshold the call counts are small enough
  that one variant moves Ti/Tv by several tenths. Plotted as bare points the
  series invites comparisons that a single call would reverse, and the reader
  has no way to see that. Every Ti/Tv panel therefore carries exact binomial
  intervals and the retained-call count at each threshold.

  Flagged calls are drawn open. Calls at a flagged lineage position, and any
  position named in --flag-positions, are drawn as open symbols so that a
  maximum resting on one of them is visible as such. The published maxima are
  quoted from the unflagged calls.
"""

import argparse
import csv
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

BASES = "ACGT"
ALL_SUBS = ["T>A", "A>C", "A>G", "G>A", "T>C", "A>T",
            "G>C", "T>G", "C>A", "C>T", "C>G", "G>T"]
TRANSITIONS = {"A>G", "G>A", "C>T", "T>C"}

COL = {"T>A": "#C8541A", "other transversion": "#B08968",
       "transition": "#1F6F6B", "neutral": "#3A3A3A", "meta": "#6B6B6B",
       "gnomad": "#B07A2B"}
CALLER_COL = {"Present workflow": "#1F6F6B", "Mutect2": "#C8541A",
              "mutserve": "#3B6FA8"}


def style(base=9):
    plt.rcParams.update({
        "font.family": "sans-serif", "font.size": base,
        "axes.titlesize": base, "axes.labelsize": base,
        "legend.fontsize": base - 1, "xtick.labelsize": base - 2,
        "ytick.labelsize": base - 2, "axes.spines.top": False,
        "axes.spines.right": False, "axes.titlelocation": "left",
        "axes.titleweight": "normal", "xtick.direction": "out",
        "ytick.direction": "out", "legend.frameon": False,
        "savefig.dpi": 400, "pdf.fonttype": 42, "ps.fonttype": 42,
    })


def panel_letter(ax, letter, dx=-0.13, dy=1.10):
    ax.text(dx, dy, letter, transform=ax.transAxes, fontweight="bold",
            fontsize=plt.rcParams["font.size"] + 1, va="bottom", ha="left")


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def f_or_none(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def load_calls(path, flag_positions):
    out = []
    for r in read_tsv(path):
        body = r["variant"].split(".", 1)[1]
        pos, ref, alt = int(body[:-3]), body[-3], body[-1]
        sub = f"{ref}>{alt}"
        lineage = (r.get("lineage_position", "") or "").strip().lower()
        out.append({
            "pos": pos, "sub": sub, "vaf": float(r["vaf_pct"]),
            "cls": "T>A" if sub == "T>A" else
                   ("transition" if sub in TRANSITIONS else "other transversion"),
            "flag": lineage.startswith("yes") or pos in flag_positions,
        })
    return out


# ---------------------------------------------------------------------------
# Figure 5
# ---------------------------------------------------------------------------

def figure5(calls, sweep, limits, out_path, gnomad_titv):
    import numpy as np
    stat_limit = (limits.get("statistical_limit") or {}).get("limit_pct")
    emp = limits.get("selected_threshold_pct")
    ta_max = limits.get("ta_max_vaf_pct")

    fig, (axA, axB, axC) = plt.subplots(
        1, 3, figsize=(8.2, 3.7), gridspec_kw=dict(width_ratios=[1.95, 1, 1], wspace=0.42))
    fig.subplots_adjust(top=0.84, bottom=0.34)

    rng = np.random.default_rng(0)
    for i, s in enumerate(ALL_SUBS):
        rows = [c for c in calls if c["sub"] == s]
        if not rows:
            axA.text(i, 0.88, "n.d.", ha="center", va="bottom", rotation=90,
                     fontsize=plt.rcParams["font.size"] - 2, color=COL["meta"])
            continue
        x = i + rng.uniform(-0.17, 0.17, len(rows))
        for flag in (False, True):
            sel = [j for j, c in enumerate(rows) if c["flag"] == flag]
            if not sel:
                continue
            kw = (dict(facecolors="none", edgecolors=COL[rows[0]["cls"]], linewidths=0.9)
                  if flag else dict(color=COL[rows[0]["cls"]], alpha=0.75, linewidths=0))
            axA.scatter([x[j] for j in sel], [rows[j]["vaf"] for j in sel],
                        s=11, zorder=3, **kw)

    if emp:
        axA.axhline(emp, ls="--", lw=0.9, color=COL["neutral"], zorder=1)
    if stat_limit:
        axA.axhline(stat_limit, ls=":", lw=0.9, color="#8A8A8A", zorder=1)
    if ta_max:
        axA.annotate(f"T>A ceiling {ta_max:.2f}%", xy=(0.3, ta_max), xytext=(0.2, 165),
                     fontsize=plt.rcParams["font.size"] - 2, color=COL["T>A"],
                     arrowprops=dict(arrowstyle="-", lw=0.7, color=COL["T>A"]))
    axA.set_yscale("log")
    axA.set_xticks(range(len(ALL_SUBS)))
    axA.set_xticklabels(ALL_SUBS, rotation=90)
    axA.set_yticks([1, 10, 100]); axA.set_yticklabels(["1", "10", "100"])
    axA.set_ylim(0.8, 330); axA.set_xlim(-0.7, 11.6)
    axA.set_ylabel("allele fraction (%)")
    axA.set_title(f"T>A capped at {ta_max:.2f}%; transitions are not"
                  if ta_max else "Allele fraction by substitution class")

    handles = [plt.Line2D([], [], ls="", marker="o", ms=4, color=COL[c], label=c)
               for c in ("T>A", "other transversion", "transition")]
    handles.append(plt.Line2D([], [], ls="", marker="o", ms=4, mfc="none",
                              mec=COL["meta"], markeredgewidth=0.9, label="flagged position"))
    if emp:
        handles.append(plt.Line2D([], [], ls="--", lw=0.9, color=COL["neutral"],
                                  label=f"{emp:g}% empirical limit"))
    if stat_limit:
        handles.append(plt.Line2D([], [], ls=":", lw=0.9, color="#8A8A8A",
                                  label=f"{stat_limit:.2f}% statistical limit"))
    axA.legend(handles=handles, loc="upper left", bbox_to_anchor=(-0.03, -0.37),
               ncol=3, columnspacing=1.1, handletextpad=0.35, labelspacing=0.22,
               borderpad=0.0)

    thr = [float(r["min_vaf_pct"]) for r in sweep]
    tt = [f_or_none(r["titv"]) for r in sweep]
    lo = [f_or_none(r["titv_ci_lo"]) for r in sweep]
    hi = [f_or_none(r["titv_ci_hi"]) for r in sweep]
    if gnomad_titv:
        axB.axhline(gnomad_titv, ls="--", lw=0.9, color=COL["gnomad"], zorder=1)
        axB.text(0.3, gnomad_titv * 2.7, f"gnomAD {gnomad_titv:.2f}", ha="left",
                 fontsize=plt.rcParams["font.size"] - 2, color=COL["gnomad"])
    axB.errorbar(thr, tt, yerr=[[t - l for t, l in zip(tt, lo)],
                                [h - t for t, h in zip(tt, hi)]],
                 fmt="o-", ms=4, lw=1.2, color=COL["transition"],
                 ecolor=COL["transition"], elinewidth=0.9, capsize=2.2, zorder=3)
    if emp:
        axB.axvline(emp, ls=":", lw=0.9, color="#8A8A8A", zorder=1)
    for r, l in zip(sweep, lo):
        axB.annotate(r["calls"], xy=(float(r["min_vaf_pct"]), l), xytext=(0, -9),
                     textcoords="offset points", ha="center",
                     fontsize=plt.rcParams["font.size"] - 2, color=COL["meta"])
    axB.set_yscale("log")
    axB.set_yticks([0.3, 1, 3, 10]); axB.set_yticklabels(["0.3", "1", "3", "10"])
    axB.set_ylim(0.13, 34); axB.set_xlim(0, max(thr) + 1)
    axB.set_xticks([t for t in thr])
    axB.set_xlabel("minimum allele fraction (%)"); axB.set_ylabel("Ti/Tv")
    axB.set_title("Ti/Tv meets gnomAD\nexpectation at %g%%" % emp if emp
                  else "Ti/Tv by threshold")

    axC.plot(thr, [int(r["calls"]) for r in sweep], "o-", ms=4, lw=1.2,
             color=COL["neutral"], label="all calls", zorder=3)
    axC.plot(thr, [int(r["ta_calls"]) for r in sweep], "s--", ms=4, lw=1.2,
             color=COL["T>A"], label="T>A calls", zorder=3)
    if emp:
        axC.axvline(emp, ls=":", lw=0.9, color="#8A8A8A", zorder=1)
    axC.set_xlim(0, max(thr) + 1)
    axC.set_ylim(-6, max(int(r["calls"]) for r in sweep) * 1.15)
    axC.set_xticks([t for t in thr])
    axC.set_xlabel("minimum allele fraction (%)"); axC.set_ylabel("calls retained")
    axC.set_title("T>A eliminated at %g%%,\nat a cost in yield" % emp if emp
                  else "Calls retained")
    axC.legend(loc="upper right", handletextpad=0.4, labelspacing=0.25, borderpad=0.1)

    for ax, L, dx in ((axA, "a", -0.115), (axB, "b", -0.26), (axC, "c", -0.26)):
        panel_letter(ax, L, dx=dx)
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Figure S2
# ---------------------------------------------------------------------------

def _venn(ax, sets, names, title):
    """Three-way Venn with the region counts written in. Circles are fixed and
    equal: the regions are not drawn to scale and the caption says so, because
    scaled circles for counts spanning two orders of magnitude are unreadable."""
    import numpy as np
    pos = [(-0.40, 0.26), (0.40, 0.26), (0.0, -0.42)]
    for (x, y), n in zip(pos, names):
        ax.add_patch(plt.Circle((x, y), 0.62, facecolor=CALLER_COL[n], alpha=0.20,
                                edgecolor=CALLER_COL[n], lw=1.0))
    get = lambda *k: sets.get("|".join(k), 0)
    labels = [
        ((-0.72, 0.42), get(names[0])),
        ((0.72, 0.42), get(names[1])),
        ((0.0, -0.86), get(names[2])),
        ((0.0, 0.52), get(names[0], names[1])),
        ((-0.46, -0.22), get(names[0], names[2])),
        ((0.46, -0.22), get(names[1], names[2])),
        ((0.0, 0.02), get(names[0], names[1], names[2])),
    ]
    for (x, y), v in labels:
        ax.text(x, y, str(v), ha="center", va="center", fontweight="bold",
                fontsize=plt.rcParams["font.size"])
    for (x, y), n, va in zip([(-0.78, 1.00), (0.78, 1.00), (0.0, -1.22)], names,
                             ("bottom", "bottom", "top")):
        ax.text(x, y, f"{n}\n({sets.get('TOTAL ' + n, 0)})", ha="center", va=va,
                color=CALLER_COL[n], fontweight="bold",
                fontsize=plt.rcParams["font.size"] - 1)
    ax.set_xlim(-1.5, 1.5); ax.set_ylim(-1.5, 1.4)
    ax.set_aspect("equal"); ax.axis("off")
    # Indented past the panel letter, which an axis-off panel would otherwise
    # sit directly on top of.
    ax.set_title("      " + title, loc="left", pad=6)


def figure_s2(caller_sweep, sets, out_path, gnomad_titv, threshold):
    fig = plt.figure(figsize=(8.2, 6.4))
    gs = fig.add_gridspec(2, 2, hspace=0.62, wspace=0.30,
                          left=0.09, right=0.97, top=0.92, bottom=0.10)
    axA, axB = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])
    axC, axD = fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])

    callers = []
    for r in caller_sweep:
        if r["caller"] not in callers:
            callers.append(r["caller"])

    if gnomad_titv:
        axA.axhline(gnomad_titv, ls="--", lw=0.9, color=COL["gnomad"], zorder=1)
        axA.text(0.97, gnomad_titv * 1.35, f"gnomAD {gnomad_titv:.2f}", ha="right",
                 transform=axA.get_yaxis_transform(which="grid"),
                 fontsize=plt.rcParams["font.size"] - 2, color=COL["gnomad"])
    for i, n in enumerate(callers):
        rs = [r for r in caller_sweep if r["caller"] == n]
        x = [float(r["min_vaf_pct"]) + (i - 1) * 0.12 for r in rs]   # dodge
        y = [f_or_none(r["titv"]) for r in rs]
        lo = [f_or_none(r["titv_ci_lo"]) for r in rs]
        hi = [f_or_none(r["titv_ci_hi"]) for r in rs]
        axA.errorbar(x, y, yerr=[[a - b for a, b in zip(y, lo)],
                                 [b - a for a, b in zip(y, hi)]],
                     fmt="o-", ms=3.5, lw=1.1, color=CALLER_COL.get(n, "#555"),
                     ecolor=CALLER_COL.get(n, "#555"), elinewidth=0.8,
                     capsize=2.0, label=n, zorder=3)
    axA.axvline(threshold, ls=":", lw=0.9, color="#8A8A8A", zorder=1)
    axA.set_yscale("log")
    axA.set_yticks([0.3, 1, 3, 10]); axA.set_yticklabels(["0.3", "1", "3", "10"])
    axA.set_ylim(0.12, 60)
    axA.set_xlabel("minimum allele fraction (%)"); axA.set_ylabel("Ti/Tv")
    axA.set_title("Ti/Tv by threshold; callers are not\nseparable above the limit")
    axA.legend(loc="lower right", handletextpad=0.4, labelspacing=0.2)

    for n in callers:
        rs = [r for r in caller_sweep if r["caller"] == n]
        axB.plot([float(r["min_vaf_pct"]) for r in rs], [int(r["ta_calls"]) for r in rs],
                 "o-", ms=3.5, lw=1.1, color=CALLER_COL.get(n, "#555"), label=n, zorder=3)
    axB.axvline(threshold, ls=":", lw=0.9, color="#8A8A8A", zorder=1)
    axB.set_xlabel("minimum allele fraction (%)"); axB.set_ylabel("T>A calls")
    axB.set_title("T>A eliminated at %g%% in\nevery caller" % threshold)

    names = ["Present workflow", "Mutect2", "mutserve"]
    _venn(axC, sets["all_calls"], names, "All calls")
    _venn(axD, sets[f"sites_union_at_{threshold:g}pct"], names,
          f"Sites at \u2265{threshold:g}% in any caller")

    fig.text(0.09, 0.035,
             "c, d: regions not drawn to scale; calls matched by sample, position and "
             "alternate allele.\nd: sites where any caller reports \u2265%g%%; a caller is "
             "counted if it made the call at \u22651%%." % threshold,
             fontsize=plt.rcParams["font.size"] - 2, color=COL["meta"], va="top")

    for ax, L in ((axA, "a"), (axB, "b")):
        panel_letter(ax, L, dx=-0.17)
    for ax, L in ((axC, "c"), (axD, "d")):
        panel_letter(ax, L, dx=0.0, dy=1.02)
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--calls", required=True, help="variants_annotated.tsv")
    p.add_argument("--sweep", required=True, help="threshold_sweep.tsv")
    p.add_argument("--limits", required=True, help="detection_limit.json")
    p.add_argument("--caller-sweep", help="caller_threshold.tsv")
    p.add_argument("--caller-sets", help="caller_sets.json")
    p.add_argument("--outdir", required=True)
    p.add_argument("--flag-positions", default="",
                   help="extra positions drawn as flagged, e.g. 3106")
    p.add_argument("--font-size", type=float, default=9)
    a = p.parse_args()

    os.makedirs(a.outdir, exist_ok=True)
    style(a.font_size)
    flags = {int(x) for x in a.flag_positions.split(",") if x.strip()}
    limits = json.load(open(a.limits))
    gnomad_titv = limits.get("gnomad_titv")

    f5 = os.path.join(a.outdir, "Figure5_detection_limit.pdf")
    figure5(load_calls(a.calls, flags), read_tsv(a.sweep), limits, f5, gnomad_titv)
    print("wrote", f5)

    if a.caller_sweep and a.caller_sets:
        sets = json.load(open(a.caller_sets))
        thr = limits.get("selected_threshold_pct") or 5.0
        fs2 = os.path.join(a.outdir, "FigureS2_caller_benchmark.pdf")
        figure_s2(read_tsv(a.caller_sweep), sets, fs2, gnomad_titv, thr)
        print("wrote", fs2)


if __name__ == "__main__":
    main()
