#!/usr/bin/env python3
"""Reproduce Figure 2 (tv_bounds_vs_r.pdf) and export the exact k = 19 horizons.

For the complete-flag discrepancy manuscript
"Discrepancy of Complete Flags for Subsets and Cyclic Arcs in GF(2^k)^*".

Figure 2 plots the total variation discrepancy TV(p, q) of contiguous cyclic
arcs against the horizon length r (logarithmic vertical axis):

  (a) k = 8  (M = 255,     f(x) = x^8 + x^4 + x^3 + x^2 + 1, alpha = x mod f):
      all 254 proper horizons 1 <= r <= 254.
  (b) k = 19 (M = 524,287, f(x) = x^19 + x^5 + x^2 + x + 1, alpha = x mod f):
      a sampled grid of 73 horizons.

Sampled k = 19 grid (73 horizons), as extracted from the vector paths of the
published figure:
  * left tail   L = [1, 2, 5, 10, 25, 50, 100, 250, 500, 1000, 2000, 4000,
                     7000, 10000, 15000, 20000]                       (16 values)
  * middle      round(linspace(25000, M - 25000, 41))               (41 values,
                     including round(M/2) = 262144 = ceil(M/2))
  * right tail  [M - r for r in reversed(L)]                        (16 values)

For every horizon the script computes, exactly and over all M starting shifts,
  D_min(k, r), D_bar(k, r), D_max(k, r)
of the contiguous r-arcs of the polynomial-basis flag with generator
alpha = x mod f.  The stratum (degree) sequence d_t is the degree of
x^t mod f in the basis {1, x, ..., x^(k-1)}.  With c_j(t) the number of
indices in the window {t, ..., t+r-1} (mod M) whose stratum is j,
  TV = sum_j |M c_j(t) - r 2^j| / (2 r M),
so all extrema and the average are obtained from exact integer numerators.
Window counts are evaluated for all shifts at once from prefix sums
(vectorized with NumPy), which keeps the full k = 19 scan to a few seconds.

Analytic comparison curves (as drawn in the figure):
  subset_max   1 - r/M                                        (Theorem 1)
  S_r_over_rM  S(r)/(r M),  S(r) = (1/2) sum_j min((r 2^j) mod M,
               M - (r 2^j) mod M)                              (Theorem 1)
  univ_floor   (2^(k-1) - 1)/(r M)                             (Theorem 1)
  parseval_ub  (k 2^(k/2) / (4 M)) sqrt((M - r)/r)             (Theorem 3(a))
  parseval_lb  (2^(k/2) / (2 M)) sqrt((M - r)/r)               (Theorem 3(b))
  fourier_ub   (k 2^(k/2) / (4 r)) ((2/pi) ln(2 r') + 2/3),
               r' = min(r, M - r)  (for r' = 1: k 2^(k/2)/(4 r)) (Theorem 2)

Outputs (written next to this script):
  tv_bounds_vs_r.pdf        Figure 2
  k19_exact_horizons.csv    the 73 exact k = 19 horizons with columns
      r,D_min,D_bar,D_max,S_r_over_rM,univ_floor,parseval_ub,parseval_lb,fourier_ub,subset_max

Options:
  --outdir DIR   write the outputs to DIR instead of the script directory
  --check        additionally verify the Table 3 midpoint row (k = 19,
                 r = floor(M/2) = 262143) and the plotted midpoints

Requires Python 3.8+, NumPy and Matplotlib.
"""

import argparse
import csv
import math
import os
import sys
import time
from decimal import Decimal, localcontext
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))

CASES = {
    8: (1 << 8) | (1 << 4) | (1 << 3) | (1 << 2) | 1,          # x^8+x^4+x^3+x^2+1
    19: (1 << 19) | (1 << 5) | (1 << 2) | (1 << 1) | 1,        # x^19+x^5+x^2+x+1
}

CSV_COLUMNS = [
    "r", "D_min", "D_bar", "D_max", "S_r_over_rM", "univ_floor",
    "parseval_ub", "parseval_lb", "fourier_ub", "subset_max",
]

K19_LEFT_TAIL = [1, 2, 5, 10, 25, 50, 100, 250, 500, 1000, 2000, 4000,
                 7000, 10000, 15000, 20000]


# --------------------------------------------------------------------------
# Sequences and exact sliding-window scans
# --------------------------------------------------------------------------

def degree_sequence(k, poly):
    """Stratum index of x^t mod f for t = 0, ..., M-1 (period M = 2^k - 1)."""
    M = (1 << k) - 1
    x = 1
    degs = np.empty(M, dtype=np.int64)
    seen = set()
    for t in range(M):
        if x in seen:
            raise RuntimeError("sequence period shorter than M; polynomial not primitive")
        seen.add(x)
        degs[t] = x.bit_length() - 1
        x <<= 1
        if x & (1 << k):
            x ^= poly
    if x != 1:
        raise RuntimeError("sequence did not close")
    return degs


def scan_horizon(k, degs, r):
    """Exact (min, sum, max) of sum_j |M c_j(t) - r 2^j| over all M shifts t."""
    M = len(degs)
    dd = np.concatenate([degs, degs])
    num = np.zeros(M, dtype=np.int64)
    for j in range(k):
        pref = np.concatenate([[0], np.cumsum(dd == j, dtype=np.int64)])
        counts = pref[r:r + M] - pref[:M]
        num += np.abs(M * counts - (r << j))
    return int(num.min()), int(num.sum()), int(num.max())


def scan_horizons(k, horizons):
    """Exact rows for the given horizons: dict r -> dict of Fractions."""
    M = (1 << k) - 1
    degs = degree_sequence(k, CASES[k])
    rows = {}
    for r in horizons:
        r = int(r)
        mn, total, mx = scan_horizon(k, degs, r)
        den = 2 * r * M
        rows[r] = {
            "D_min": Fraction(mn, den),
            "D_bar": Fraction(total, den * M),
            "D_max": Fraction(mx, den),
        }
    return rows


def k19_grid():
    """The 73 sampled horizons of Figure 2(b)."""
    M = (1 << 19) - 1
    middle = [int(v) for v in np.round(np.linspace(25000, M - 25000, 41))]
    right = [M - r for r in reversed(K19_LEFT_TAIL)]
    grid = list(K19_LEFT_TAIL) + middle + right
    assert len(grid) == 73 and len(set(grid)) == 73 and grid == sorted(grid)
    return grid


# --------------------------------------------------------------------------
# Analytic bounds
# --------------------------------------------------------------------------

def cyclic_shift_sum(k, r):
    """S(r) = (1/2) sum_j min((r 2^j) mod M, M - (r 2^j) mod M)."""
    M = (1 << k) - 1
    return sum(min((r << j) % M, M - (r << j) % M) for j in range(k)) // 2


def analytic_bounds(k, r):
    M = (1 << k) - 1
    rp = min(r, M - r)
    root = math.sqrt((M - r) / r)
    if rp == 1:
        fourier = (k / 4) * 2 ** (k / 2) / r
    else:
        fourier = (k / 4) * 2 ** (k / 2) * ((2 / math.pi) * math.log(2 * rp) + 2 / 3) / r
    return {
        "S_r_over_rM": Fraction(cyclic_shift_sum(k, r), r * M),
        "univ_floor": Fraction((1 << (k - 1)) - 1, r * M),
        "parseval_ub": (k * 2 ** (k / 2) / 4) * root / M,
        "parseval_lb": (2 ** (k / 2) / 2) * root / M,
        "fourier_ub": fourier,
        "subset_max": Fraction(M - r, M),
    }


def decimal_str(value, digits=20):
    """Fixed significant-digit decimal representation of a Fraction or float."""
    with localcontext() as ctx:
        ctx.prec = digits
        if isinstance(value, Fraction):
            d = Decimal(value.numerator) / Decimal(value.denominator)
        else:
            d = Decimal(repr(float(value)))
        return format(+d, "f") if d != 0 else "0"


def write_csv(path, k, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(CSV_COLUMNS)
        for r in sorted(rows):
            vals = dict(rows[r])
            vals.update(analytic_bounds(k, r))
            w.writerow([r] + [decimal_str(vals[c]) for c in CSV_COLUMNS[1:]])


# --------------------------------------------------------------------------
# Figure
# --------------------------------------------------------------------------

COL_BAND = "#3b75af"      # contiguous range [D_min, D_max]
COL_MAX = "#b83227"       # exact D_max
COL_MIN = "#1f4e79"       # exact D_min
COL_SUBSET_MAX = "#444444"
COL_PARSEVAL_UB = "#d97706"
COL_PARSEVAL_LB = "#8c1d18"
COL_SUBSET_MIN = "#1b8a5a"
COL_UNIV = "#111111"
COL_FOURIER = "#7a3e9d"


def make_figure(path, data8, data19):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter

    plt.rcParams.update({
        "font.family": "serif",
        "font.serif": ["DejaVu Serif"],
        "mathtext.fontset": "cm",
        "pdf.fonttype": 3,
    })

    W, H = 524.1, 640.34275
    fig = plt.figure(figsize=(W / 72, H / 72))
    left, width, height = 51.2 / W, 446.4 / W, 207.9 / H
    ax_a = fig.add_axes([left, (H - 278.1) / H, width, height])
    ax_b = fig.add_axes([left, (H - 602.424) / H, width, height])

    def arrays(rows):
        rs = np.array(sorted(rows))
        get = lambda key: np.array([float(rows[int(r)][key]) for r in rs])
        return rs, get("D_min"), get("D_bar"), get("D_max")

    # ---------------- panel (a): k = 8 ----------------
    k, M = 8, 255
    rs, dmin, dbar, dmax = arrays(data8)
    dense = np.arange(1, M)
    b = [analytic_bounds(k, int(r)) for r in dense]
    ax_a.fill_between(rs, dmin, dmax, color=COL_BAND, alpha=0.15, lw=0,
                      label=r"Contiguous range $[D_{\min}, D_{\max}]$")
    h_smax, = ax_a.plot(dense, [1 - r / M for r in dense], color=COL_SUBSET_MAX,
                        ls="--", lw=1.3, label=r"Subset max $1 - r/M$ (Thm. 1)")
    h_pub, = ax_a.plot(dense, [float(x["parseval_ub"]) for x in b], color=COL_PARSEVAL_UB,
                       ls="--", lw=1.35, label=r"Parseval UB on $D_{\min},\,\overline{D}$ (Thm. 3)")
    h_max, = ax_a.plot(rs, dmax, color=COL_MAX, lw=1.45, label=r"Exact $D_{\max}(2,8,r)$")
    h_plb, = ax_a.plot(dense, [float(x["parseval_lb"]) for x in b], color=COL_PARSEVAL_LB,
                       ls=":", lw=1.25, label=r"Parseval LB on $D_{\max}$ (Thm. 3)")
    h_min, = ax_a.plot(rs, dmin, color=COL_MIN, lw=1.45, label=r"Exact $D_{\min}(2,8,r)$")
    h_smin, = ax_a.plot(dense, [float(x["S_r_over_rM"]) for x in b], color=COL_SUBSET_MIN,
                        lw=1.1, label=r"Subset min $S_2(r)/(rM)$ (Thm. 1)")
    h_univ, = ax_a.plot(dense, [float(x["univ_floor"]) for x in b], color=COL_UNIV,
                        ls=":", lw=1.15, label=r"Universal LB $(2^{k-1}-1)/(rM)$")
    band_a = ax_a.collections[-1]
    ax_a.set_xlim(0, 256)
    ax_a.set_ylim(0.0014, 1.35)
    ax_a.set_yscale("log")
    ax_a.set_xticks([0, 50, 100, 150, 200, 250])
    ax_a.legend(handles=[h_smax, h_pub, band_a, h_max, h_plb, h_min, h_smin, h_univ],
                loc="lower center", bbox_to_anchor=(0.5, 1.0 + 8.0 / 207.9),
                ncol=3, fontsize=7.7, framealpha=0.95, borderaxespad=0.0,
                handlelength=1.75, columnspacing=1.2)

    # ---------------- panel (b): k = 19 ----------------
    k, M = 19, (1 << 19) - 1
    rs, dmin, dbar, dmax = arrays(data19)
    # all horizons up to 3,000, then a geometric sample (smooth on the
    # linear axis and visually identical to plotting every horizon)
    dense = np.unique(np.concatenate([
        np.arange(1, 3001),
        np.round(np.geomspace(3000, M - 1, 3000)).astype(int),
    ]))
    b = [analytic_bounds(k, int(r)) for r in dense]
    ax_b.fill_between(rs, dmin, dmax, color=COL_BAND, alpha=0.17, lw=0,
                      label=r"Contiguous range $[D_{\min}, D_{\max}]$")
    band_b = ax_b.collections[-1]
    ax_b.fill_between(dense, [float(x["univ_floor"]) for x in b],
                      [k / (4 * r) for r in dense],
                      color=COL_SUBSET_MIN, alpha=0.2, lw=0,
                      label=r"Subset floor band $[\frac{2^{k-1}-1}{rM},\, \frac{k}{4r}]$")
    floor_b = ax_b.collections[-1]
    h_smax, = ax_b.plot(dense, 1 - dense / M, color=COL_SUBSET_MAX, ls="--", lw=1.3,
                        label=r"Subset max $1 - r/M$ (Thm. 1)")
    h_fou, = ax_b.plot(dense, [float(x["fourier_ub"]) for x in b], color=COL_FOURIER,
                       ls="-.", lw=1.6, label=r"Fourier UB on $D_{\max}$ (Thm. 2)")
    h_pub, = ax_b.plot(dense, [float(x["parseval_ub"]) for x in b], color=COL_PARSEVAL_UB,
                       ls="--", lw=1.45, label=r"Parseval UB on $D_{\min},\,\overline{D}$ (Thm. 3)")
    h_max, = ax_b.plot(rs, dmax, color=COL_MAX, lw=1.5, label=r"Exact $D_{\max}(2,19,r)$")
    h_plb, = ax_b.plot(dense, [float(x["parseval_lb"]) for x in b], color=COL_PARSEVAL_LB,
                       ls=":", lw=1.35, label=r"Parseval LB on $D_{\max}$ (Thm. 3)")
    h_min, = ax_b.plot(rs, dmin, color=COL_MIN, lw=1.5, label=r"Exact $D_{\min}(2,19,r)$")
    for xr in (27666, 496621):
        ax_b.axvline(xr, color=COL_FOURIER, ls=":", lw=0.9, alpha=0.5)
    ax_b.set_xlim(0, M)
    ax_b.set_ylim(7e-7, 1.5)
    ax_b.set_yscale("log")
    ax_b.set_xticks([0, 100000, 200000, 300000, 400000, 500000])
    ax_b.xaxis.set_major_formatter(FuncFormatter(lambda v, pos: f"{int(v):,}"))
    ax_b.legend(handles=[h_smax, h_fou, h_pub, band_b, h_max, h_plb, h_min, floor_b],
                loc="lower center", bbox_to_anchor=(0.5, 1.0 + 8.0 / 207.9),
                ncol=3, fontsize=7.7, framealpha=0.95, borderaxespad=0.0,
                handlelength=1.75, columnspacing=1.2)

    # annotation: arrow from the text box up to the Fourier curve
    ax_b.annotate("", xy=(0.5, 0.812), xytext=(0.5, 0.783), xycoords="axes fraction",
                  arrowprops=dict(arrowstyle="->", color=COL_FOURIER, lw=0.85,
                                  shrinkA=0, shrinkB=0))
    ax_b.text(0.5, 0.722, r"Thm. 2 $< 1 - r/M$" + "\n" + r"on $(0.053M,\, 0.947M)$",
              transform=ax_b.transAxes, ha="center", va="center", fontsize=8.0,
              color=COL_FOURIER, linespacing=1.2,
              bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=COL_FOURIER,
                        lw=0.7, alpha=0.92))

    for ax in (ax_a, ax_b):
        ax.yaxis.set_major_locator(LogLocator(base=10))
        ax.yaxis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10) * 0.1,
                                              numticks=100))
        ax.yaxis.set_minor_formatter(NullFormatter())
        ax.grid(True, which="major", ls=":", lw=0.6, color="#b0b0b0", alpha=0.65)
        ax.tick_params(axis="both", which="major", labelsize=9.0)
        ax.set_xlabel(r"Horizon length $r$", fontsize=10.2)
        ax.set_ylabel(r"Total variation $\mathrm{TV}(p, q_{\mathrm{law}})$", fontsize=10.2)

    xc = (51.2 + 497.6) / 2 / W  # titles are centred over the axes
    fig.text(xc, 1 - 15.85 / H, r"(a) $k = 8$ ($M = 255$, $f(x) = x^8 + x^4 + x^3 + x^2 + 1$): all $254$ proper horizons",
             ha="center", va="baseline", fontsize=10.2)
    fig.text(xc, 1 - 340.174 / H, r"(b) $k = 19$ ($M = 524{,}287$, $f(x) = x^{19} + x^5 + x^2 + x + 1$): exact envelope, Fourier, and Parseval bounds",
             ha="center", va="baseline", fontsize=10.2)

    fig.savefig(path, metadata={"CreationDate": None})
    plt.close(fig)


# --------------------------------------------------------------------------
# Checks
# --------------------------------------------------------------------------

TABLE3_K19 = {  # Table 3, row k = 19, r = floor(M/2) = 262143
    "D_min": ("0.00025", 5), "D_bar": ("0.00073", 5), "parseval_ub": ("0.00656", 5),
    "parseval_lb": ("0.00069", 5), "D_max": ("0.00137", 5), "fourier_ub": ("0.1187", 4),
    "S_r_over_rM": ("1.91e-6", 2),
}


def check_midpoint(data19):
    k, M = 19, (1 << 19) - 1
    r = M // 2
    row = dict(scan_horizons(k, [r])[r])
    row.update(analytic_bounds(k, r))
    ok = True
    print(f"Midpoint check, k = 19, r = floor(M/2) = {r} (Table 3):")
    for key, (reported, nd) in TABLE3_K19.items():
        v = row[key]
        if isinstance(v, Fraction):
            with localcontext() as ctx:
                ctx.prec = 50
                dv = Decimal(v.numerator) / Decimal(v.denominator)
        else:
            dv = Decimal(repr(float(v)))
        if "e" in reported:
            mant, ex = reported.split("e")
            q = Decimal(10) ** (int(ex) - len(mant.split(".")[1]))
            target = Decimal(reported)
        else:
            q = Decimal(10) ** -nd
            target = Decimal(reported)
        rounded = (dv / q).quantize(Decimal(1)) * q
        good = rounded == target
        ok &= good
        exact = decimal_str(v, 25)
        print(f"  {key:12s} exact {exact}  -> reported {reported}  {'OK' if good else 'MISMATCH'}")
    if 262144 in data19:
        print("  plotted grid point r = ceil(M/2) = 262144: "
              + ", ".join(f"{key} = {decimal_str(data19[262144][key], 12)}"
                          for key in ("D_min", "D_bar", "D_max")))
    return ok


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--outdir", default=HERE)
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args(argv)
    os.makedirs(args.outdir, exist_ok=True)
    t0 = time.time()

    data8 = scan_horizons(8, range(1, 255))
    t8 = time.time()
    grid = k19_grid()
    data19 = scan_horizons(19, grid)
    t19 = time.time()

    csv19 = os.path.join(args.outdir, "k19_exact_horizons.csv")
    write_csv(csv19, 19, data19)
    fig_path = os.path.join(args.outdir, "tv_bounds_vs_r.pdf")
    make_figure(fig_path, data8, data19)
    t1 = time.time()

    print(f"k = 8:  {len(data8)} horizons scanned in {t8 - t0:.2f} s")
    print(f"k = 19: {len(data19)} horizons scanned in {t19 - t8:.2f} s")
    print(f"wrote {fig_path}")
    print(f"wrote {csv19}")
    print(f"total runtime {t1 - t0:.2f} s")
    if args.check:
        if not check_midpoint(data19):
            print("midpoint check FAILED")
            return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
