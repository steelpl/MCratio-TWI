"""Draw docs/overview.png from overview_data.mat (see export_overview_data.m).

Usage: python make_overview.py overview_data.mat ../overview.png
Needs numpy, scipy and matplotlib.
"""
import sys
import datetime as dt
import numpy as np
import scipy.io as sio
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

plt.rcParams.update({
    "font.size": 10, "axes.titlesize": 10, "axes.labelsize": 10,
    "legend.fontsize": 9, "xtick.labelsize": 8, "ytick.labelsize": 8,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.titlelocation": "left", "legend.frameon": False,
    "savefig.dpi": 400, "savefig.bbox": "tight",
})

d = sio.loadmat(sys.argv[1], squeeze_me=True)
out = sys.argv[2]
TWI, R, ws, rem = d["TWIw"], d["R"], d["ws"], d["remain"]
n = TWI.shape[0]
c0 = int(d["Nei"])
sel = ~np.isnan(rem)          # cells kept by Steps 1-4
masked = ws != 1              # waterside or high-CV cells (Step 1)
C_Q, C_CTR, C_EXT = "#0072B2", "#9A9A9A", "#000000"


def outline(ax, mask, **kw):
    """Draw the outer edges of a cell mask."""
    for i, j in zip(*np.where(mask)):
        for di, dj, xs, ys in [(-1, 0, [j - .5, j + .5], [i - .5, i - .5]),
                               (1, 0, [j - .5, j + .5], [i + .5, i + .5]),
                               (0, -1, [j - .5, j - .5], [i - .5, i + .5]),
                               (0, 1, [j + .5, j + .5], [i - .5, i + .5])]:
            ii, jj = i + di, j + dj
            if not (0 <= ii < n and 0 <= jj < n and mask[ii, jj]):
                ax.plot(xs, ys, solid_capstyle="projecting", **kw)


def decorate(ax):
    for i, j in zip(*np.where(masked)):
        ax.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, fill=False,
                                   hatch="////", edgecolor="0.35", linewidth=0))
    outline(ax, sel, color="black", lw=1.6)
    ax.plot(c0, c0, marker="*", ms=11, mfc="white", mec="black", mew=0.9, zorder=5)
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_xlim(-.5, n - .5); ax.set_ylim(n - .5, -.5)
    for side in ax.spines.values():
        side.set_visible(True)


def rmean(x, k=15):
    """Centred k-day running mean that ignores NaN."""
    x = np.asarray(x, float); v = ~np.isnan(x)
    num = np.convolve(np.where(v, x, 0), np.ones(k), "same")
    den = np.convolve(v, np.ones(k), "same")
    m = num / np.where(den > 0, den, np.nan)
    m[den < k / 2] = np.nan
    return m


def z(x):
    x = np.asarray(x, float)
    return (x - np.nanmean(x)) / np.nanstd(x)


fig = plt.figure(figsize=(7.2, 2.9))
gs = fig.add_gridspec(1, 4, width_ratios=[1, 1, 0.32, 1.75], wspace=0.5,
                      left=0.04, right=0.95, bottom=0.2, top=0.86)
ax1, ax2, ax3 = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[0, 3])

im1 = ax1.imshow(TWI, cmap="YlGnBu", interpolation="nearest")
decorate(ax1)
cb1 = fig.colorbar(im1, ax=ax1, fraction=0.046, pad=0.03, ticks=[4, 6, 8, 10])
cb1.set_label("TWI"); cb1.outline.set_visible(False)
ax1.set_title("Floodplain: high TWI")

im2 = ax2.imshow(R, cmap="PuOr_r", norm=TwoSlopeNorm(0, vmin=-0.4, vmax=0.8), interpolation="nearest")
decorate(ax2)
cb2 = fig.colorbar(im2, ax=ax2, fraction=0.046, pad=0.03, ticks=[-0.4, 0, 0.4, 0.8])
cb2.set_label("R with discharge"); cb2.outline.set_visible(False)
ax2.set_title("Selected cells: high R")

t = np.array([dt.date.fromordinal(int(v) - 366) for v in d["dates"]])   # MATLAB datenum
ax3.plot(t, rmean(z(np.log(d["q"]))), color=C_Q, lw=1.3, label="Discharge (log)")
ax3.plot(t, rmean(z(d["ctr"])), color=C_CTR, lw=1.0, label=f"Gauge cell (R = {d['Rctr']:.2f})")
ax3.plot(t, rmean(z(d["ext"])), color=C_EXT, lw=1.3, label=f"Selected cells (R = {d['Rext']:.2f})")
ax3.set_ylabel("Standardised,\n15-day mean")
ax3.set_title("Extracted signal follows discharge")
ax3.xaxis.set_major_locator(mdates.YearLocator())
ax3.xaxis.set_minor_locator(mdates.MonthLocator(bymonth=[4, 7, 10]))
ax3.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
ax3.set_ylim(-2.1, 4.4)
ax3.margins(x=0.01)
ax3.legend(loc="upper left", handlelength=1.4, borderaxespad=0.1, labelspacing=0.25)

for ax, letter, dx in [(ax1, "a", -0.16), (ax2, "b", -0.16), (ax3, "c", -0.3)]:
    ax.text(dx, 1.02, letter, transform=ax.transAxes, fontsize=11, fontweight="bold",
            va="bottom", ha="left")

handles = [Line2D([], [], marker="*", ls="none", ms=10, mfc="white", mec="black", label="Gauge"),
           Patch(facecolor="white", edgecolor="black", lw=1.6, label="Cells selected by Steps 1-4"),
           Patch(facecolor="white", edgecolor="0.35", hatch="////", lw=0,
                 label="Waterside or high-CV cells (masked)")]
fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.0, 0.0), ncol=3,
           handlelength=1.3, columnspacing=1.2)
fig.savefig(out)
