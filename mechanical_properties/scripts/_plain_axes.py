"""
Shared axis helpers for the Mec_Property figures.

Two rules hold for every figure drawn with these helpers:

1. No power of ten anywhere on an axis. Tick labels are written as plain
   decimals (0.02, 150, 18000), with no "1e-2" or "x10^4" offset text, and
   with only as many decimals as the tick spacing needs. Each quantity is
   reported on the microscopic scale that keeps its numbers readable
   (ns, rad/ns, kDa*nm^2/ns, J/mol, pN*nm, 1/us), so a plain decimal is
   always enough.

2. No normalisation. Distributions are drawn as the number of frames that
   fall in each bin of stated width (a smoothed histogram), so the curve of
   each replica carries its real counts and its area equals its number of
   frames. Probability densities (area = 1) are only drawn on request.
"""

import math

import numpy as np
from matplotlib.ticker import Formatter, MaxNLocator
from scipy import stats

NICE_STEPS = [1, 2, 2.5, 5, 10]

# Okabe & Ito (2008) colour-blind-safe palette. The first four (blue,
# vermillion, black, reddish purple) are the set of four distinct hues that
# stays most apart under simulated deuteranopia, protanopia and tritanopia
# (Machado et al. 2009; smallest pairwise difference 22.7 CIELAB units).
# Each series also gets its own line style (LINESTYLES), so the replicas
# can still be told apart when printed in black and white.
OKABE_ITO = ["#0072B2",  # blue
             "#D55E00",  # vermillion
             "#000000",  # black
             "#CC79A7",  # reddish purple
             "#56B4E9",  # sky blue
             "#E69F00",  # orange
             "#009E73",  # bluish green
             "#F0E442"]  # yellow (last: low contrast on white)
LINESTYLES = ["-", "--", "-.", ":", (0, (5, 1)), (0, (3, 1, 1, 1, 1, 1)),
              (0, (1, 1)), (0, (8, 2))]


def series_style(i):
    """Colour and line style of the i-th series (replica, variant, vector)."""
    return OKABE_ITO[i % len(OKABE_ITO)], LINESTYLES[i % len(LINESTYLES)]


def _decimals_for(values, max_dec=6):
    """Fewest decimals that write every value in `values` exactly."""
    vals = [v for v in values if np.isfinite(v)]
    if not vals:
        return 0
    for d in range(max_dec + 1):
        scale = 10 ** d
        if all(abs(v * scale - round(v * scale)) < 1e-6 * max(1.0, abs(v * scale))
               for v in vals):
            return d
    return max_dec


def fmt_plain(value, ref=None):
    """Plain decimal text of a single number, without a power of ten."""
    if value is None or not np.isfinite(value):
        return "nan"
    ref = abs(value) if ref is None else abs(ref)
    if ref == 0:
        return "0"
    if ref >= 100:
        d = 0
    elif ref >= 10:
        d = 1
    elif ref >= 1:
        d = 2
    else:
        # three significant digits below one: 0.123, 0.0123, 0.00123
        d = min(8, 2 - int(math.floor(math.log10(ref))))
    return f"{value:.{d}f}"


class PlainFormatter(Formatter):
    """Tick labels as plain decimals, no offset and no scientific notation."""

    def __call__(self, x, pos=None):
        locs = [v for v in getattr(self, "locs", []) if np.isfinite(v)]
        d = _decimals_for(locs) if locs else _decimals_for([x])
        if abs(x) < 0.5 * 10 ** (-d):
            x = 0.0
        text = f"{x:.{d}f}"
        if text.startswith("-") and float(text) == 0:
            text = text[1:]
        return text.replace("-", "−")

    def get_offset(self):
        return ""


def plain_axis(axis, nbins=6):
    axis.set_major_locator(MaxNLocator(nbins=nbins, steps=NICE_STEPS))
    axis.set_major_formatter(PlainFormatter())


def plain_axes(ax, x=True, y=True, nbins=6):
    """Apply plain tick labels to one or both axes of `ax`."""
    if x:
        plain_axis(ax.xaxis, nbins)
    if y:
        plain_axis(ax.yaxis, nbins)


def nice_number(x):
    """Closest number of the form {1, 2, 2.5, 5} x 10^k to x."""
    if x <= 0 or not np.isfinite(x):
        return 1.0
    k = math.floor(math.log10(x))
    base = 10 ** k
    best = min(NICE_STEPS, key=lambda s: abs(s * base - x))
    return best * base


def common_range(arrays, pad=0.02):
    """Axis range shared by every array, with a small margin."""
    lo, hi = np.inf, -np.inf
    for v in arrays:
        v = np.asarray(v, dtype=float)
        v = v[np.isfinite(v)]
        if v.size:
            lo = min(lo, float(v.min()))
            hi = max(hi, float(v.max()))
    if not np.isfinite(lo) or not np.isfinite(hi) or hi <= lo:
        return 0.0, 1.0
    span = hi - lo
    lo2 = lo - pad * span
    # quantities that cannot be negative should not get a negative axis
    if lo >= 0 and lo2 < 0:
        lo2 = 0.0
    return lo2, hi + pad * span


def bin_width_for(lo, hi, nbins=50):
    return nice_number((hi - lo) / nbins)


def distribution_curve(values, lo, hi, bin_width, normalize=False, npts=500):
    """Smoothed histogram of `values` on [lo, hi].

    Returns (x, y). With normalize=False, y is the number of frames per bin
    of width `bin_width` (area under the curve = number of frames). With
    normalize=True it is the probability density (area = 1).
    """
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    x = np.linspace(lo, hi, npts)
    if values.size < 3 or np.ptp(values) == 0:
        return x, np.zeros_like(x)
    dens = stats.gaussian_kde(values)(x)
    if normalize:
        return x, dens
    return x, dens * values.size * bin_width


def distribution_ylabel(bin_width, unit, normalize=False):
    if normalize:
        return f"Probability density (1/{unit})" if unit else "Probability density"
    w = f"{bin_width:.{_decimals_for([bin_width])}f}"
    return f"Frames per bin ({w} {unit})" if unit else f"Frames per bin ({w})"


def drop_initial_zero(times, values):
    """The first frame of each replica has no previous frame, so its
    rotational quantities are written as 0. Leave it out of plots and
    statistics, where it would sit as an artificial point at zero."""
    times = np.asarray(times)
    values = np.asarray(values)
    if values.size > 1 and values[0] == 0:
        return times[1:], values[1:]
    return times, values


def inertia_tensor(r, m):
    """Inertia tensor about the origin of r (positions relative to the COM)."""
    mr = m[:, None] * r
    r2 = np.sum(mr * r)
    return r2 * np.eye(3) - mr.T @ r


# ----------------------------------------------------------------------
# Drawing helpers shared by v1_v2_angles.py and rotational_properties.py
# ----------------------------------------------------------------------

BASE_FONT = 14


def setup_rc():
    import matplotlib.pyplot as plt
    plt.rcParams.update({
        "font.size": BASE_FONT,
        "axes.labelsize": BASE_FONT + 1,
        "axes.titlesize": BASE_FONT + 1,
        "axes.titlelocation": "left",
        "axes.titleweight": "normal",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 1.2,
        "xtick.labelsize": BASE_FONT,
        "ytick.labelsize": BASE_FONT,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "xtick.major.width": 1.2,
        "ytick.major.width": 1.2,
        "legend.fontsize": BASE_FONT - 1,
        "legend.frameon": False,
        "axes.formatter.useoffset": False,
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
    })


def style_axes(ax):
    ax.grid(False)
    plain_axes(ax)


def plot_timeseries(ax, series, ylabel, lw=0.9):
    """series: list of (label, times_ns, values)."""
    for i, (label, t, v) in enumerate(series):
        c, ls = series_style(i)
        ax.plot(t, v, color=c, ls=ls, lw=lw, alpha=0.85, label=label)
    ax.set_xlabel("Time (ns)")
    ax.set_ylabel(ylabel)
    style_axes(ax)


def plot_distribution(ax, series, name, unit, normalize=False):
    """series: list of (label, values). Returns the mean of the replica means."""
    arrays = [np.asarray(v, dtype=float) for _, v in series]
    lo, hi = common_range(arrays)
    bw = bin_width_for(lo, hi)
    means = []
    for i, (label, v) in enumerate(series):
        v = np.asarray(v, dtype=float)
        v = v[np.isfinite(v)]
        if v.size < 3:
            continue
        c, ls = series_style(i)
        x, y = distribution_curve(v, lo, hi, bw, normalize=normalize)
        ax.plot(x, y, color=c, ls=ls, lw=2.4, label=label)
        means.append(float(np.mean(v)))
    ax.set_xlim(lo, hi)
    ax.set_ylim(0, None)
    ax.set_xlabel(f"{name} ({unit})" if unit else name)
    ax.set_ylabel(distribution_ylabel(bw, unit, normalize))
    style_axes(ax)
    return float(np.mean(means)) if means else float("nan")


def add_mean(ax, mean, unit):
    if np.isfinite(mean):
        ax.text(1.0, 1.02, f"Mean = {fmt_plain(mean)} {unit}".rstrip(),
                transform=ax.transAxes, ha="right", va="bottom",
                fontsize=BASE_FONT - 1)


def figure_legend(fig, ax, ncol=None):
    h, l = ax.get_legend_handles_labels()
    if not h:
        return
    # kept on the figure so that finish() can see whether it runs into the title
    fig._mp_legend = fig.legend(h, l, loc="upper right", ncol=ncol or min(len(h), 4),
                                frameon=False, bbox_to_anchor=(0.995, 1.0), handlelength=3)


def finish(fig, suptitle, paths, dpi=300):
    """Title, layout and save to every path in `paths` (png and svg)."""
    import matplotlib.pyplot as plt
    title = fig.suptitle(suptitle, x=0.01, ha="left", fontsize=BASE_FONT + 2) if suptitle else None
    # title and legend share the top line; where they would run into each other the legend goes to
    # a line of its own under the title, and the panels lose the height of that extra line
    lines = 1
    leg = getattr(fig, "_mp_legend", None)
    if title is not None and leg is not None:
        fig.canvas.draw()
        r = fig.canvas.get_renderer()
        tb, lb = title.get_window_extent(r), leg.get_window_extent(r)
        if tb.x1 > lb.x0 - 6 and tb.y1 > lb.y0 and tb.y0 < lb.y1:
            lines = 1 + max(1.0, lb.height / max(tb.height, 1.0))
            leg.set_bbox_to_anchor((0.995, 1 - (tb.height * 1.25) / fig.bbox.height),
                                   transform=fig.transFigure)
    top = 1 - (0.55 * lines / fig.get_figheight())
    fig.tight_layout(rect=(0, 0, 1, top))
    # tight_layout keeps a generous margin above the panel titles; move the
    # panels up until their highest text sits just under the title line
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    h = fig.bbox.height
    highest = max(ax.get_tightbbox(r).y1 for ax in fig.axes) / h
    ceiling = top - 0.01
    leg = getattr(fig, "_mp_legend", None)
    if leg is not None:
        ceiling = min(ceiling, leg.get_window_extent(r).y0 / h - 0.01)
    shift = ceiling - highest
    if shift > 0:
        sp = fig.subplotpars
        fig.subplots_adjust(top=min(0.99, sp.top + shift))
    for p in paths:
        fig.savefig(p, dpi=dpi)
    plt.close(fig)


def plot_msd(ax, entries, k=2):
    """entries: list of dicts with label, lags_ns, msd, msd_err, fit_ns,
    fit_values, D_mus, r2. The fitted line is drawn only over the lag
    window the fit used."""
    for i, e in enumerate(entries):
        c, ls = series_style(i)
        ax.errorbar(e["lags_ns"], e["msd"], yerr=e["msd_err"], color=c, ls=ls,
                    lw=1.8, capsize=2, elinewidth=0.9,
                    label=f"{e['label']}  D = {fmt_plain(e['D_mus'])} µs⁻¹, "
                          f"R² = {e['r2']:.2f}")
        ax.plot(e["fit_ns"], e["fit_values"], color="white", lw=4.6, zorder=5)
        ax.plot(e["fit_ns"], e["fit_values"], color=c, ls=(0, (1, 1)), lw=2.6,
                zorder=6)
    if entries:
        ax.plot([], [], color="0.3", ls=(0, (1, 1)), lw=2.6,
                label=f"linear fit, ⟨θ²⟩ = {k}·D·t (over the fitted lags)")
    ax.set_xlim(0, None)
    ax.set_ylim(0, None)
    ax.set_xlabel("Lag time (ns)")
    ax.set_ylabel("⟨θ²(t)⟩ (rad²)")
    style_axes(ax)
    ax.legend(loc="upper left", handlelength=3)


def write_msd_tsv(path, entries):
    """Angular MSD curves, one block of columns per replica, lag in ns."""
    import csv
    n = max(len(e["lags_ns"]) for e in entries)
    header = ["lag_ns"]
    for e in entries:
        header += [f"{e['label']}_msd_rad2", f"{e['label']}_sem_rad2"]
    with open(path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(header)
        lags = max(entries, key=lambda e: len(e["lags_ns"]))["lags_ns"]
        for k in range(n):
            row = [f"{lags[k]:.4f}"]
            for e in entries:
                if k < len(e["msd"]):
                    row += [f"{e['msd'][k]:.6g}", f"{e['msd_err'][k]:.6g}"]
                else:
                    row += ["", ""]
            w.writerow(row)


def fit_window(n_lags):
    """Number of initial MSD lags used by the linear fit (first ~20 %,
    at least 5 and at most 30). Fit and plot both use this function."""
    return max(5, min(n_lags // 5, 30))
