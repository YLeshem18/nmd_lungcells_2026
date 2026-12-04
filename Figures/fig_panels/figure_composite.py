"""
Figure 1 composite — A-E.

2026-11-16: panel F (KEGG ER protein-processing pathway) was REMOVED from
Figure 1 and moves to the supplement. The layout was a GridSpec(3, 2) of six
identical 6x4 in cells; dropping F would have left a hole in row 3, so panel E
now SPANS both columns of row 3 and is rendered by make_panels.R at 12x4 in.
Nothing is stretched: every panel is still placed at its own aspect ratio.

  Row 1: A SR vs LR correlation   | B isoform landscape sharing
  Row 2: C DIE volcano            | D NMD logFC SR vs LR
  Row 3: E NMD-susceptible sharing (full width)

Previous version kept at figure_composite_BACKUP_2026-11-16.py.
"""

import sys
from pathlib import Path

import matplotlib.image as mpimg
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

HERE = Path(__file__).resolve().parent
LIB = Path("../repo_clone_test/nmd_isopair_analysis/figures/lib").resolve()
if LIB.exists():
    sys.path.insert(0, str(LIB))

plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Arial", "Helvetica Neue", "Helvetica", "DejaVu Sans"]
plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42

LBL_FS = 22
LBL_COLOR = "#111111"
CELL_W, CELL_H = 6.0, 4.0
N_COLS, N_ROWS = 2, 3

# (letter, filename, row, col-slice)
PANELS = [
    ("A", "panelA_correlation.png", 0, slice(0, 1)),
    ("B", "panelB_landscape.png",   0, slice(1, 2)),
    ("C", "panelC_volcano.png",     1, slice(0, 1)),
    ("D", "panelD_logfc_box.png",   1, slice(1, 2)),
    ("E", "panelE_sharing.png",     2, slice(0, 2)),   # full width
]


def build_figure():
    missing = [f for _, f, _, _ in PANELS if not (HERE / f).exists()]
    if missing:
        raise SystemExit("missing panel PNGs: " + ", ".join(missing))

    fig = plt.figure(figsize=(CELL_W * N_COLS, CELL_H * N_ROWS))
    gs = GridSpec(N_ROWS, N_COLS, figure=fig,
                  hspace=0.10, wspace=0.02,
                  left=0.005, right=0.995, top=0.96, bottom=0.005)
    for letter, fname, row, cols in PANELS:
        ax = fig.add_subplot(gs[row, cols])
        ax.imshow(mpimg.imread(str(HERE / fname)), aspect="auto")
        ax.set_xticks([])
        ax.set_yticks([])
        for s in ax.spines.values():
            s.set_visible(False)
        ax.text(-0.005, 1.02, letter, transform=ax.transAxes,
                fontsize=LBL_FS, fontweight="bold", color=LBL_COLOR,
                ha="left", va="bottom")
    return fig


def main():
    fig = build_figure()
    pdf = HERE / "figure_composite.pdf"
    png = HERE / "Figure_composite.png"
    fig.savefig(pdf, facecolor="white")
    fig.savefig(png, dpi=300, facecolor="white")
    print(f"Saved: {pdf.name} and {png.name}  (panels A-E, F removed)")


if __name__ == "__main__":
    main()
