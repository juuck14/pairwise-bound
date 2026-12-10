"""Figure 1 of the final report: the 11 pieces of M(p, q), plain black-and-white, default fonts.

    python report/plot_figure.py          (from the repository root, venv active)
    python report/plot_figure.py slide    (larger labels, for the slides)

Boundaries are traced on a grid as in scripts/plot_regions.py; the exact inequalities
are in results/regions/REGIONS.md. Gray pieces: R-N BP-type bound equals M (claims C9).
"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from scripts.plot_regions import label_spots, piece_labels

plt.rcParams.update({"font.family": "DejaVu Sans"})
SLIDE = sys.argv[1:] == ["slide"]
Z = 1.55 if SLIDE else 1.0

grid, labels, ids = piece_labels(1200)
active = sorted({int(k) for k in np.unique(labels) if k >= 0})
exact = [ids.index(v) for v in ("V02", "V16", "V18")]

fig, ax = plt.subplots(figsize=(3.4, 3.4), dpi=300)
shade = np.where(np.isin(labels, exact), 1.0, np.nan)
ax.imshow(shade, origin="lower", extent=(0, 1, 0, 1), interpolation="nearest",
          cmap=matplotlib.colors.ListedColormap(["#d9d9d9"]), vmin=0, vmax=1)
for k in active:
    ax.contour(grid, grid, (labels == k).astype(float), levels=[0.5], colors="black", linewidths=0.5)
ax.plot([0, 1], [0, 1], color="black", linewidth=0.8)
ax.plot([0, 0], [0, 1], color="black", linewidth=0.8)
ax.plot([0, 1], [1, 1], color="black", linewidth=0.8)

marker = (0.4, 0.6)
for name, (x, y, d) in label_spots(grid, labels, ids, active, avoid=marker, radius=0.07).items():
    ax.text(x, y, name, ha="center", va="center", fontsize=Z * (6.5 if d > 40 else 5.2))
ax.plot(*marker, marker="o", markersize=Z * 2.6, color="black")

ax.set_xlim(0, 1)
ax.set_ylim(0, 1)
ax.set_aspect("equal")
ax.set_xticks([0, 0.25, 0.5, 0.75, 1])
ax.set_yticks([0, 0.25, 0.5, 0.75, 1])
ax.tick_params(labelsize=Z * 6.5, length=2.5, width=0.5)
for s in ax.spines.values():
    s.set_linewidth(0.5)
ax.set_xlabel("$p$", fontsize=Z * 8)
ax.set_ylabel("$q$", fontsize=Z * 8, rotation=0, labelpad=6)
out = ROOT / "report" / ("figure1_slide.png" if SLIDE else "figure1.png")
fig.savefig(out, bbox_inches="tight")
print("wrote", out.relative_to(ROOT))
