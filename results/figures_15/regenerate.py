"""Regenerate every figure and every table of the read-out-lead review.

    python regenerate.py              figures into figures/, tables to stdout
    python regenerate.py tables       tables only, no matplotlib needed

This is the copy that ships inside handoff_lead/ as regenerate.py. It reads nothing
but the CSV files next to it: no network share, no box cache, no viewer, no Abaqus
export, no internet. numpy is required; scipy is used for the fit and falls back to a
coarse grid search if it is missing; matplotlib is needed only for the figures.

The series convention is the one the manuscript already uses: red unidirectional, blue
bidirectional, filled circles from the LT camera, stars from HT. Identity is carried by
marker shape as well as hue, so the panels survive print and colour vision deficiency;
the grid and the axes stay recessive, and every panel with two or more series carries a
legend.
"""

import csv
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
FIGS = os.path.join(HERE, "figures")
TARGET = 1.3793103448275863          # 3 frames at 2175 Hz, the common lead
PAPER_FIT = (1359.0, 0.271, 0.2167)  # the coefficients printed in the manuscript

INK = "#1c1c1c"
MUTED = "#6b6b6b"
GRID = "#d8d8d8"
UNI, BIDI = "#b3272d", "#1f5fa8"     # the manuscript convention
PUB, REC = "#8a8a8a", "#1f5fa8"


def read(name):
    with open(os.path.join(HERE, name), newline="") as fh:
        return list(csv.DictReader(fh))


def f(r, k):
    v = r[k]
    return float(v) if v not in ("", None) else float("nan")


# --------------------------------------------------------------------------- fit
def model(x, a, b, c):
    return a * np.power(x, -b) * np.exp(-c / x)


def fit(x, y, p0=(1124.0, 0.21, 0.044)):
    try:
        from scipy.optimize import curve_fit
        p, _ = curve_fit(model, x, y, p0=p0, maxfev=400000)
    except Exception:                                  # coarse fallback
        best, p = None, p0
        for a in np.linspace(600, 2200, 60):
            for b in np.linspace(0.05, 0.6, 60):
                for c in np.linspace(0.0, 1.2, 40):
                    r = ((y - model(x, a, b, c)) ** 2).sum()
                    if best is None or r < best:
                        best, p = r, (a, b, c)
    res = y - model(x, *p)
    r2 = 1.0 - (res ** 2).sum() / ((y - y.mean()) ** 2).sum()
    return tuple(float(v) for v in p), float(r2), float(np.sqrt((res ** 2).mean()))


# ------------------------------------------------------------------------ tables
def tables():
    print("=" * 104)
    print("THE LEAD   dn frames in each preset own clock; stand-off = V x lead")
    print("")
    print("  %-6s %-5s %5s %4s %9s %11s %10s %10s" % (
        "preset", "scan", "V", "dn", "frame ms", "lead ms", "stand-off", "sim lead"))
    for r in read("lead_table.csv"):
        print("  %-6s %-5s %5s %4s %9.5f %11.4f %8.0f um %8.3f ms" % (
            r["preset"], r["scan"], r["V_mms"], r["dn_frames"], f(r, "frame_ms"),
            f(r, "lead_ms"), f(r, "standoff_um"), f(r, "sim_effective_lead_ms")))
    print("")
    print("  the simulated region is read 0.27-0.48 ms before the laser reaches its")
    print("  centre, the camera 0.83-1.65 ms: one footprint, two clocks.")

    print("")
    print("=" * 104)
    print("THE CASE-WISE COMPARISON UNDER EACH CONVENTION")
    print("")
    print("  %-2s %-40s %7s %7s %6s %6s %7s" % (
        "id", "convention", "rms K", "bias K", "r", "slope", "r_hrt"))
    for r in read("options.csv"):
        print("  %-2s %-40s %7.1f %+7.1f %6.3f %6.2f %+7.3f" % (
            r["id"], r["convention"][:40], f(r, "rms_K"), f(r, "bias_K"), f(r, "r"),
            f(r, "slope_sim_vs_meas"), f(r, "r_hrt_meas")))

    print("")
    print("=" * 104)
    print("dT/dlead   MEASURED AGAINST SIMULATED, EACH OVER THAT CASE OWN INTERVAL")
    print("")
    g = read("gradient_cases.csv")
    gm = np.array([f(r, "measured_K_per_ms") for r in g])
    gs = np.array([f(r, "simulated_K_per_ms") for r in g])
    print("  %d cases   measured %+.1f K/ms   simulated %+.1f   ratio of means %.2f"
          "   median ratio %.2f   r %.3f" % (
              len(g), gm.mean(), gs.mean(), gs.mean() / gm.mean(),
              np.median(gs / gm), np.corrcoef(gm, gs)[0, 1]))
    for L in (6.0, 4.0, 2.0):
        k = [i for i, r in enumerate(g) if f(r, "L_mm") == L]
        print("    %g mm   measured %+6.1f   simulated %+6.1f   ratio %.2f   (%d cases)"
              % (L, gm[k].mean(), gs[k].mean(), gs[k].mean() / gm[k].mean(), len(k)))
    print("")
    print("  along a bidirectional vector, pooled over every bidi LT run:")
    for r in read("gradient_profile.csv"):
        print("    %4.1f-%4.1f mm from the turnaround  median %+6.1f  mean %+6.1f  "
              "n %4d" % (f(r, "mm_from_turnaround_lo"), f(r, "mm_from_turnaround_hi"),
                         f(r, "median_K_per_ms"), f(r, "mean_K_per_ms"),
                         int(f(r, "n_points"))))

    print("")
    print("=" * 104)
    print("THE HRT RELATION   T(x) = a x^-b exp(-c/x)")
    print("")
    print("  %-54s %8s %7s %8s %6s %6s %6s" % (
        "fit", "a", "b", "c ms", "R2", "rms K", "n"))
    for r in read("hrt_fits.csv"):
        print("  %-54s %8.1f %7.3f %8.4f %6.3f %6.1f %6d" % (
            r["fit"][:54], f(r, "a"), f(r, "b"), f(r, "c_ms"), f(r, "r2"),
            f(r, "rms_K"), int(f(r, "n_readings"))))
    print("")
    print("  the axis matters: a fit on x = HRT is the one Figure 15b draws, a fit on")
    print("  x = HRT - lead is the physical cooling time, and the two sets of")
    print("  coefficients are NOT interchangeable.")


# ----------------------------------------------------------------------- figures
def style(ax, xlabel, ylabel, title=None):
    ax.set_facecolor("white")
    ax.grid(True, color=GRID, lw=0.6, zorder=0)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(GRID)
    ax.tick_params(colors=MUTED, labelsize=9, length=3)
    ax.set_xlabel(xlabel, color=INK, fontsize=10)
    ax.set_ylabel(ylabel, color=INK, fontsize=10)
    if title:
        ax.set_title(title, color=INK, fontsize=11, loc="left", pad=10)


def save(fig, name):
    if not os.path.isdir(FIGS):
        os.makedirs(FIGS)
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(FIGS, "%s.%s" % (name, ext)), dpi=300,
                    bbox_inches="tight", facecolor="white")
    print("  wrote figures/%s.png and .pdf" % name)


def fig_15a(plt, rows, tag, name):
    fig, ax = plt.subplots(figsize=(7.2, 4.0))
    spec = [("uni", "LT", UNI, "o", 13), ("uni", "HT", UNI, "*", 34),
            ("bidi", "LT", BIDI, "o", 13), ("bidi", "HT", BIDI, "*", 34)]
    for scan, src, col, mk, size in spec:
        q = [r for r in rows if r["scan"] == scan and r["src"] == src]
        if not q:
            continue
        ax.scatter([f(r, "hrt_ms") for r in q], [f(r, "T_C") for r in q],
                   s=size, marker=mk, facecolor=col, edgecolor="none", alpha=0.45,
                   linewidths=0, zorder=3,
                   label="%s %s  (%d)" % (scan, src, len(q)))
    style(ax, "hatch return time (ms)", "pre-heating temperature (degC)",
          "Pre-heating against hatch return time - %s" % tag)
    leg = ax.legend(frameon=False, fontsize=9, loc="upper right", labelcolor=INK)
    for h in leg.legend_handles:
        h.set_alpha(1.0)
    save(fig, name)
    plt.close(fig)


def fig_15b(plt, rows, tag, name):
    x = np.array([f(r, "hrt_ms") for r in rows])
    y = np.array([f(r, "T_C") for r in rows])
    k = x > 0.02
    x, y = x[k], y[k]
    p, r2, rms = fit(x, y)
    fig, ax = plt.subplots(figsize=(7.2, 4.0))
    ax.scatter(x, y, s=10, color=MUTED, alpha=0.25, edgecolor="none", zorder=2,
               label="readings  (%d)" % len(x))
    g = np.linspace(max(x.min(), 0.05), x.max(), 400)
    ax.fill_between(g, model(g, *p) - 1.96 * rms, model(g, *p) + 1.96 * rms,
                    color=REC, alpha=0.12, lw=0, zorder=3,
                    label="95 % observation band")
    ax.plot(g, model(g, *p), color=REC, lw=2.0, zorder=4,
            label="this fit  a %.0f  b %.3f  c %.3f  R2 %.3f" % (p[0], p[1], p[2], r2))
    ax.plot(g, model(g, *PAPER_FIT), color=INK, lw=1.4, ls="--", zorder=5,
            label="manuscript  a %.0f  b %.3f  c %.4f" % PAPER_FIT)
    style(ax, "hatch return time (ms)", "pre-heating temperature (degC)",
          "The fitted HRT model - %s" % tag)
    ax.legend(frameon=False, fontsize=8.5, loc="upper right", labelcolor=INK)
    save(fig, name)
    plt.close(fig)
    return p, r2, rms


def fig_parity(plt, cases):
    fig, ax = plt.subplots(figsize=(5.6, 5.4))
    mm = {6.0: "o", 4.0: "s", 2.0: "^"}
    lo, hi = 300.0, 1150.0
    ax.plot([lo, hi], [lo, hi], color=MUTED, lw=1.0, ls=":", zorder=2, label="1:1")
    for col, key, lab in ((PUB, "meas_published", "as published"),
                          (REC, "meas_recommended", "LT at 1.379 ms, HT left")):
        m = np.array([f(r, key) for r in cases])
        s = np.array([f(r, "sim_published") for r in cases])
        for L in (6.0, 4.0, 2.0):
            k = [i for i, r in enumerate(cases) if f(r, "L_mm") == L]
            ax.scatter(m[k], s[k], s=42, marker=mm[L], facecolor="none",
                       edgecolor=col, linewidths=1.3, zorder=4,
                       label="%s, %g mm" % (lab, L))
        sl = np.polyfit(m, s, 1)
        ax.plot([lo, hi], np.polyval(sl, [lo, hi]), color=col, lw=1.6, zorder=3,
                label="%s, slope %.2f" % (lab, sl[0]))
    style(ax, "measured case mean (degC)", "simulated case mean (degC)",
          "Simulation against measurement, 36 cases")
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_aspect("equal")
    ax.legend(frameon=False, fontsize=7.5, loc="upper left", labelcolor=INK, ncol=1)
    save(fig, "fig_parity")
    plt.close(fig)


def fig_gradient(plt, g):
    gm = np.array([f(r, "measured_K_per_ms") for r in g])
    gs = np.array([f(r, "simulated_K_per_ms") for r in g])
    fig, ax = plt.subplots(figsize=(5.6, 5.2))
    hi = 1.05 * max(gm.max(), gs.max())
    ax.plot([0, hi], [0, hi], color=MUTED, lw=1.0, ls=":", zorder=2, label="1:1")
    ratio = gs.mean() / gm.mean()
    ax.plot([0, hi], [0, ratio * hi], color=INK, lw=1.3, zorder=3,
            label="ratio of means %.2f" % ratio)
    mm = {6.0: "o", 4.0: "s", 2.0: "^"}
    for scan, col in (("uni", UNI), ("bidi", BIDI)):
        for L in (6.0, 4.0, 2.0):
            k = [i for i, r in enumerate(g)
                 if r["scan"] == scan and f(r, "L_mm") == L]
            if not k:
                continue
            ax.scatter(gm[k], gs[k], s=46, marker=mm[L], facecolor="none",
                       edgecolor=col, linewidths=1.3, zorder=4,
                       label="%s %g mm" % (scan, L))
    style(ax, "measured dT/dlead (K/ms)", "simulated dT/dlead (K/ms)",
          "How fast the pre-heat decays, measured and simulated")
    ax.set_xlim(0, hi)
    ax.set_ylim(0, hi)
    ax.set_aspect("equal")
    ax.legend(frameon=False, fontsize=8, loc="upper left", labelcolor=INK)
    save(fig, "fig_gradient")
    plt.close(fig)


def fig_profile(plt, prof):
    x = [0.5 * (f(r, "mm_from_turnaround_lo") + f(r, "mm_from_turnaround_hi"))
         for r in prof]
    med = [f(r, "median_K_per_ms") for r in prof]
    mean = [f(r, "mean_K_per_ms") for r in prof]
    fig, ax = plt.subplots(figsize=(7.0, 3.6))
    ax.axhline(0.0, color=MUTED, lw=1.0, ls=":", zorder=2)
    ax.plot(x, med, color=BIDI, lw=2.0, marker="o", ms=5, zorder=4, label="median")
    ax.plot(x, mean, color=MUTED, lw=1.4, marker="s", ms=4, ls="--", zorder=3,
            label="mean")
    for xi, yi, r in zip(x, med, prof):
        ax.annotate("%d" % int(f(r, "n_points")), (xi, yi), textcoords="offset points",
                    xytext=(0, 8), ha="center", fontsize=7, color=MUTED)
    style(ax, "distance from the turnaround (mm)", "dT/dlead (K/ms)",
          "A longer lead reads hotter - except at the turnaround")
    ax.legend(frameon=False, fontsize=9, loc="lower right", labelcolor=INK)
    save(fig, "fig_profile")
    plt.close(fig)


def fig_lead(plt, pubr, recr):
    fig, ax = plt.subplots(figsize=(7.0, 2.6))
    rows = [("as published", pubr, "lead_ms"), ("recommended", recr, "lead_used_ms")]
    labels = []
    for i, (tag, rr, key) in enumerate(rows):
        v = np.round(np.array([f(r, key) for r in rr]), 3)
        u, cc = np.unique(v, return_counts=True)
        left = 0.0
        for j in np.argsort(-cc):
            w = 100.0 * cc[j] / len(v)
            col = REC if abs(u[j] - TARGET) < 1e-3 else PUB
            ax.barh(i, w, left=left, height=0.52, color=col, edgecolor="white",
                    linewidth=2.0, zorder=3)
            if w > 6:
                ax.text(left + 0.5 * w, i, "%.3f ms\n%.0f %%" % (u[j], w),
                        ha="center", va="center", fontsize=8,
                        color="white" if col == REC else INK, zorder=4)
            left += w
        labels.append(tag)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels(labels, color=INK, fontsize=10)
    style(ax, "share of the 4350 readings of lines 6-14 (%)", "",
          "What each reading is read at")
    ax.grid(False)
    ax.set_xlim(0, 100)
    save(fig, "fig_lead")
    plt.close(fig)


def figures():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams["font.size"] = 10

    pubr = read("readings_published.csv")
    recr = read("readings_recommended.csv")
    ltr = read("readings_lt_common.csv")
    cases = read("cases.csv")
    print("")
    print("=" * 104)
    print("FIGURES")
    print("")
    fig_15a(plt, pubr, "as published", "fig15a_published")
    fig_15a(plt, recr, "LT readings at 1.379 ms, HT left", "fig15a_recommended")
    fig_15a(plt, ltr, "LT only at 1.379 ms", "fig15a_lt_common")
    p0 = fig_15b(plt, pubr, "as published", "fig15b_published")
    p1 = fig_15b(plt, recr, "LT readings at 1.379 ms, HT left", "fig15b_recommended")
    p2 = fig_15b(plt, ltr, "LT only at 1.379 ms", "fig15b_lt_common")
    fig_parity(plt, cases)
    fig_gradient(plt, read("gradient_cases.csv"))
    fig_profile(plt, read("gradient_profile.csv"))
    fig_lead(plt, pubr, recr)
    print("")
    print("  refitted here, as a check against hrt_fits.csv (x = HRT):")
    for tag, (p, r2, rms) in (("published", p0), ("recommended", p1),
                              ("LT only at 1.379 ms", p2)):
        print("    %-24s a %7.1f  b %6.3f  c %7.4f  R2 %5.3f  rms %4.1f K"
              % (tag, p[0], p[1], p[2], r2, rms))


def main():
    tables()
    if (sys.argv[1:2] or [""])[0] != "tables":
        figures()


if __name__ == "__main__":
    main()
