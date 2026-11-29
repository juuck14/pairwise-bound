"""Pairwise versus mutual independence: the ratio  max P(S >= k) / P_ind(S >= k).

All marginals equal, p_i = lam/n (n = 1000). For identical marginals the
pairwise-independent maximum equals the two-moment (Boros-Prekopa) bound
(Ramachandra-Natarajan Theorem 4.1), evaluated exactly with
pwbound.rn_bounds.bp_closed_form. The mutually independent value is the
binomial tail.

Over all p the suprema of the ratio are e/(e-1) for k = 1, e/(2(e-2)) for k = 2
and infinity for k >= 3 (claims C50, C51; notes/k2_structure.md section 22.1).
For k = 1, 2 they are approached at lam = 1 as n grows; for k = 3 the ratio
grows like 1/lam as lam -> 0.

Writes results/gap/gap_ratio.png and results/gap/gap_ratio.csv.
"""
import csv
import math
from fractions import Fraction
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from pwbound.rn_bounds import bp_closed_form  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
OUT = REPO / "results" / "gap"
N = 1000
KS = (1, 2, 3)
# categorical slots 1-3 of the dataviz reference palette (validated all-pairs on white)
COLORS = {1: "#257de0", 2: "#f47230", 3: "#00b894"}
SURFACE, INK, MUTED, GRID, AXIS = "#ffffff", "#191919", "#666666", "#e7e7e7", "#c2c2c2"
LAM_MIN, LAM_MAX = 0.05, 5.0


def pairwise_max(lam, k, n=N):
    """Exact max P(S >= k) over pairwise independent laws with p_i = lam/n."""
    p = Fraction(lam) / n
    return bp_closed_form(n, k, n * p, Fraction(n * (n - 1), 2) * p * p)


def independent_tail(lam, k, n=N):
    p = float(lam) / n
    return 1.0 - sum(math.comb(n, j) * p**j * (1 - p) ** (n - j) for j in range(k))


def ratio(lam, k, n=N):
    return float(pairwise_max(lam, k, n)) / independent_tail(lam, k, n)


def grid(points=241):
    lams = []
    for i in range(points):
        x = LAM_MIN * (LAM_MAX / LAM_MIN) ** (i / (points - 1))
        lams.append(Fraction(f"{x:.6f}"))
    lams.append(Fraction(1))
    return sorted(set(lams))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    lams = grid()
    rows = {k: [ratio(lam, k) for lam in lams] for k in KS}
    with open(OUT / "gap_ratio.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["lambda"] + [f"ratio_k{k}" for k in KS])
        for i, lam in enumerate(lams):
            w.writerow([f"{float(lam):.6f}"] + [f"{rows[k][i]:.6f}" for k in KS])

    # 2000 x 1160 px; shown at half size on a 1920 x 1080 slide (2 px lines, 1 px grid)
    dpi = 200
    pt = 72 / dpi * 2          # one display pixel in points
    plt.rcParams.update({"font.size": 11 * pt * 1.0, "mathtext.fontset": "dejavusans"})
    fig, ax = plt.subplots(figsize=(10, 5.8), dpi=dpi)
    fig.patch.set_facecolor(SURFACE)
    ax.set_facecolor(SURFACE)
    xs = [float(x) for x in lams]
    for k in KS:
        ax.plot(xs, rows[k], color=COLORS[k], lw=2 * pt, solid_capstyle="round",
                solid_joinstyle="round", label=f"k = {k}", zorder=3)
    one = lams.index(Fraction(1))
    for k in (1, 2):
        ax.plot([1.0], [rows[k][one]], "o", ms=10 * pt, color=COLORS[k], mec=SURFACE,
                mew=2 * pt, zorder=4)

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(LAM_MIN, LAM_MAX)
    ax.set_ylim(1, 25)
    xt = [0.05, 0.1, 0.2, 0.5, 1, 2, 5]
    yt = [1, 1.5, 2, 3, 5, 10, 20]
    ax.set_xticks(xt)
    ax.set_xticklabels([f"{x:g}" for x in xt])
    ax.set_yticks(yt)
    ax.set_yticklabels([f"{y:g}" for y in yt])
    ax.minorticks_off()
    ax.tick_params(colors=MUTED, labelsize=22 * pt, length=0, pad=10 * pt)
    ax.grid(True, which="major", axis="both", color=GRID, lw=1 * pt, zorder=0)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(AXIS)
        ax.spines[side].set_linewidth(1 * pt)
    ax.set_xlabel(r"$\lambda = p_1 + \cdots + p_n$", color=MUTED, fontsize=22 * pt, labelpad=10 * pt)
    ax.set_ylabel(r"$\bar{P}\ /\ P_{\mathrm{ind}}$", color=MUTED, fontsize=22 * pt, labelpad=10 * pt)

    # direct labels where the lines are well apart; the legend carries identity too
    lab = dict(fontsize=22 * pt, color=INK, zorder=5)
    ax.text(0.085, 14.5, "k = 3", **lab)
    ax.text(0.40, 1.50, "k = 2", **lab)
    ax.text(0.56, 1.13, "k = 1", **lab)
    # peak values at lambda = 1: k = 2 above-left (between the k = 2 and k = 3 lines),
    # k = 1 straight below its peak (nothing lies under the lowest line)
    ax.text(0.74, 2.0, f"{rows[2][one]:.2f}", ha="center", va="center", **lab)
    ax.text(1.0, 1.43, f"{rows[1][one]:.2f}", ha="center", va="center", **lab)
    leg = ax.legend(loc="upper right", frameon=False, fontsize=22 * pt, handlelength=1.6,
                    labelcolor=INK)
    for line in leg.get_lines():
        line.set_linewidth(3 * pt)
    fig.tight_layout(pad=0.6)
    fig.savefig(OUT / "gap_ratio.png", facecolor=SURFACE)
    print(f"wrote {OUT / 'gap_ratio.png'} and gap_ratio.csv")
    for k in KS:
        print(f"k = {k}: ratio at lambda = 1 is {rows[k][one]:.4f}, at lambda = {LAM_MIN} is {rows[k][0]:.4f}")


if __name__ == "__main__":
    main()
