"""Figures for the calibration check: counts -> temperature at each emissivity.

Reads the two calibration CSVs, the frame-by-frame comparison written by step8.py
(direct.npz) and the smooth chain in the same file, and writes the figures to $CALIB_OUT.
"""
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

import common as c

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.environ.get("CALIB_OUT", HERE)
EM_TRUE = {0.1: 0.1, 0.2: 0.2, 0.3: 0.3, 0.4: 0.4, 0.5: 0.6}   # label -> what it holds
PAPER = 0.350
# where the paper's own readings sit, in counts (step9.py)
READS = {"LT": (2500, 13541), "HT": (2741, 5538)}
# the count range an actual FLIR export covers, so the check has teeth there
VERIFIED = {"LT": (965, 15133), "HT": (2589, 7852)}

# emissivity is a magnitude, so one hue light -> dark, and the adopted value in the
# manuscript's accent so it never reads as just another rung
RAMP = {0.1: "#cfe0f1", 0.2: "#9ec1e3", 0.3: "#5d9bd4", 0.4: "#2f6fb5", 0.6: "#17457a"}
ACCENT = "#b3272d"
INK, MUTED, FAINT = "#222222", "#777777", "#eef2f7"

plt.rcParams.update({
    "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9.5,
    "legend.fontsize": 8, "xtick.labelsize": 8, "ytick.labelsize": 8,
    "axes.edgecolor": "#999999", "axes.linewidth": 0.8,
    "grid.color": "#dddddd", "grid.linewidth": 0.6,
    "figure.dpi": 150, "savefig.dpi": 300, "savefig.bbox": "tight",
    "legend.frameon": False, "axes.spines.top": False, "axes.spines.right": False,
})
D = np.load(os.path.join(HERE, "direct.npz"))


def exact(cfg, counts, em):
    """FLIR's own conversion at any emissivity, from the recovered chain."""
    A = np.interp(counts, D["%s_ucnt" % cfg], D["%s_app" % cfg],
                  left=np.nan, right=np.nan)
    y = np.interp(np.log(A / em), D["%s_lnL" % cfg], D["%s_invT" % cfg],
                  left=np.nan, right=np.nan)
    return 1.0 / y - 273.15


def grid(ax):
    ax.grid(True, which="major", zorder=0)
    ax.set_axisbelow(True)


def save(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(OUT, "%s.%s" % (name, ext)))
    plt.close(fig)
    print("  %s" % name)


def columns(cfg):
    a, cal = c.raw(cfg), c.calibration(cfg)
    lo, hi = cal["lo_i"], cal["hi_i"]
    return (a[lo:hi + 1, 0],
            [(EM_TRUE[e], e, a[lo:hi + 1, c.CALIB_EM.index(e) + 1]) for e in cal["em"]])


def band(ax, cfg, label=True):
    lo, hi = READS[cfg]
    ax.axvspan(lo, hi, color=FAINT, zorder=0)
    if label:
        ax.annotate("where the paper reads", xy=((lo + hi) / 2.0, 0.965),
                    xycoords=("data", "axes fraction"), ha="center", va="top",
                    color=MUTED, fontsize=7.5)


def shared_legend(fig, handles, labels, n):
    fig.legend(handles, labels, loc="lower center", ncol=n,
               bbox_to_anchor=(0.5, -0.09), handlelength=2.2, columnspacing=1.6)


def head(ax, text):
    ax.text(0.0, 1.15, text, transform=ax.transAxes, fontsize=11, color=INK)


# ----------------------------------------------------------------- figure 1
fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.3))
for ax, cfg, ttl in zip(axes, ("LT", "HT"),
                        ("LT preset  (2175 Hz, filter 1, 27.6 µs)",
                         "HT preset  (1209 Hz, filter 3, 707 µs)")):
    cnt, cols = columns(cfg)
    band(ax, cfg)
    for et, lab, col in cols:
        ax.plot(cnt, col, color=RAMP[et], lw=1.8, label=r"$\varepsilon$ = %.1f" % et,
                zorder=3)
    _, pc = c.em_curve(cfg, PAPER, decimated=False)
    ax.plot(cnt, pc, color=ACCENT, lw=1.8, ls=(0, (4, 1.6)), zorder=4,
            label=r"$\varepsilon$ = %.3f, the paper" % PAPER)
    cal = c.calibration(cfg)
    ax.set_title(ttl, color=INK)
    ax.set_xlabel("pixel count (DL)")
    ax.set_ylabel("temperature (°C)")
    ax.set_xlim(cal["lo"], cal["hi"])
    ax.set_yscale("log")
    ax.set_yticks([200, 300, 500, 700, 1000, 1500, 2500, 4000])
    ax.get_yaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    note = "calibrated window %.0f – %.0f counts" % (cal["lo"], cal["hi"])
    if cfg == "HT":
        note += "\nno 0.2 column in this file"
        ax.annotate("slope breaks here,\nwell above anything the paper reads",
                    xy=(8854, 1535), xytext=(10600, 700), color=MUTED, fontsize=7,
                    ha="left", va="center",
                    arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.7))
    ax.annotate(note, xy=(0.03, 0.03), xycoords="axes fraction", color=MUTED,
                fontsize=7.5)
    grid(ax)
h, l = axes[0].get_legend_handles_labels()
head(axes[0], "Count-to-temperature calibration, by emissivity")
shared_legend(fig, h, l, 6)
save(fig, "calib_curves")

# ----------------------------------------------------------------- figure 2
fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.3))
for ax, cfg in zip(axes, ("LT", "HT")):
    cnt, cols = columns(cfg)
    lo, hi = READS[cfg]
    m = (cnt >= lo * 0.85) & (cnt <= hi * 1.15)
    band(ax, cfg)
    for et, lab, col in cols:
        ax.plot(cnt[m], col[m], color=RAMP[et], lw=1.8,
                label=r"$\varepsilon$ = %.1f" % et, zorder=3)
    _, pc = c.em_curve(cfg, PAPER, decimated=False)
    ax.plot(cnt[m], pc[m], color=ACCENT, lw=1.8, ls=(0, (4, 1.6)), zorder=4,
            label=r"$\varepsilon$ = %.3f, the paper" % PAPER)
    ax.set_title("%s preset" % cfg, color=INK)
    ax.set_xlabel("pixel count (DL)")
    ax.set_ylabel("temperature (°C)")
    ax.set_xlim(cnt[m].min(), cnt[m].max())
    grid(ax)
h, l = axes[0].get_legend_handles_labels()
head(axes[0], "The same curves over the counts the pre-heat readings occupy")
shared_legend(fig, h, l, 6)
save(fig, "calib_curves_low")

# ----------------------------------------------------------------- figure 3
fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.3))
for ax, cfg in zip(axes, ("LT", "HT")):
    cn = D["%s_counts" % cfg]
    band(ax, cfg)
    for et in (0.1, 0.2, 0.3, 0.4):
        k = "%s_res_%s" % (cfg, ("%.1f" % et).replace(".", ""))
        if k not in D:
            continue
        ax.plot(cn, D[k], color=RAMP[et], lw=1.4, label=r"$\varepsilon$ = %.1f" % et,
                zorder=3)
    r = D["%s_res_035" % cfg]
    ax.plot(D["%s_chain_counts" % cfg], r, color=ACCENT, lw=1.4, ls=(0, (4, 1.6)),
            zorder=4, label=r"$\varepsilon$ = %.3f, interpolated" % PAPER)
    ax.axhline(0.0, color="#bbbbbb", lw=0.8, zorder=1)
    ax.set_ylim(-2.2, 1.2)
    ax.set_title("%s preset" % cfg, color=INK)
    ax.set_xlabel("pixel count (DL)")
    ax.set_ylabel("table − FLIR's own export (K)")
    if cfg == "LT":
        ax.annotate("the 0.4 export of this recording alone sits ~1 K off;\n"
                    "the 0.4 export of recording 567 matches the column exactly,\n"
                    "and 567 confirms the 0.2 column, which 044 never exported",
                    xy=(0.03, 0.06), xycoords="axes fraction", color=MUTED,
                    fontsize=7)
    grid(ax)
h, l = axes[0].get_legend_handles_labels()
head(axes[0], "Every column but the fifth reproduces FLIR's own conversion")
shared_legend(fig, h, l, 5)
save(fig, "calib_residual")

# ----------------------------------------------------------------- figure 4
fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.3))
for ax, cfg in zip(axes, ("LT", "HT")):
    cn = D["%s_chain_counts" % cfg]
    cnt, cols = columns(cfg)
    col = [cc for (et, lab, cc) in cols if lab == 0.5][0]
    for em, sh in ((0.50, "#5d9bd4"), (0.60, "#17457a")):
        y = D["%s_chain_%03d" % (cfg, int(em * 100))]
        ax.plot(cn, y, color=sh, lw=1.8, zorder=3,
                label=r"FLIR at $\varepsilon$ = %.1f" % em)
    ax.plot(cnt, col, color=ACCENT, lw=1.5, ls=(0, (3, 2.2)), zorder=4,
            label="the column the file labels 0.5")
    ax.set_xlim(cn.min(), cn.max())
    lo, hi = np.nanmin(D["%s_chain_%03d" % (cfg, 60)]), \
        np.nanmax(D["%s_chain_%03d" % (cfg, 50)])
    ax.set_ylim(lo - 20, hi + 20)
    d = col[np.searchsorted(cnt, cn[np.isfinite(D["%s_chain_050" % cfg])])] \
        - D["%s_chain_050" % cfg][np.isfinite(D["%s_chain_050" % cfg])]
    ax.annotate("reading it as 0.5\nis %.0f K too cold at worst" % np.abs(d).max(),
                xy=(0.04, 0.95), xycoords="axes fraction", va="top",
                color=ACCENT, fontsize=7.5)
    ax.set_title("%s preset" % cfg, color=INK)
    ax.set_xlabel("pixel count (DL)")
    ax.set_ylabel("temperature (°C)")
    grid(ax)
h, l = axes[0].get_legend_handles_labels()
head(axes[0], "The fifth column is not 0.5 — it is 0.6")
shared_legend(fig, h, l, 3)
save(fig, "calib_fifth_column")

# ----------------------------------------------------------------- figure 5
fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.3))
for ax, cfg in zip(axes, ("LT", "HT")):
    cn = D["%s_chain_counts" % cfg]
    base = D["%s_chain_035" % cfg]
    ok = np.isfinite(base)
    for d, sh in ((0.02, "#9ec1e3"), (0.05, "#2f6fb5"), (0.10, "#17457a")):
        for sgn, ls in ((+1, "-"), (-1, (0, (3, 2)))):
            v = exact(cfg, cn, PAPER + sgn * d)
            m = ok & np.isfinite(v)
            ax.plot(base[m], v[m] - base[m], color=sh, lw=1.6, ls=ls,
                    label=(r"$\pm$ %.2f" % d) if sgn > 0 else None, zorder=3)
    ax.axhline(0.0, color="#bbbbbb", lw=0.8, zorder=1)
    rlo, rhi = exact(cfg, np.array(READS[cfg], float), PAPER)
    ax.axvspan(rlo, rhi, color=FAINT, zorder=0)
    ax.annotate("where the paper reads", xy=((rlo + rhi) / 2.0, 0.03),
                xycoords=("data", "axes fraction"), ha="center", color=MUTED,
                fontsize=7.5)
    ax.set_title("%s preset" % cfg, color=INK)
    ax.set_xlabel("temperature at $\\varepsilon$ = 0.350 (°C)")
    ax.set_ylabel("shift if the emissivity moves (K)")
    grid(ax)
h, l = axes[0].get_legend_handles_labels()
h = h + [Line2D([], [], color=MUTED, lw=1.3, ls="-"),
         Line2D([], [], color=MUTED, lw=1.3, ls=(0, (3, 2)))]
l = l + ["higher emissivity", "lower emissivity"]
head(axes[0], "What the adopted emissivity is worth")
shared_legend(fig, h, l, 5)
save(fig, "calib_sensitivity")
print("figures written to %s" % os.path.abspath(OUT))
