"""Draw the inference overview from the released feature lists."""
import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

folder = Path(__file__).resolve().parent
model = folder.parent / "model"
core = set((model / "genes.txt").read_text().splitlines())
markers = json.loads((model / "markers.json").read_text())
panel = {g for sets in markers.values() for group in sets.values() for g in group}
mpl.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans", "Arial"], "font.size": 7.5,
                     "svg.fonttype": "none", "pdf.fonttype": 42})
fig = plt.figure(figsize=(7.08661417, 2.55905512))
ax = fig.add_axes([0, 0, 1, 1], xlim=(0, 180), ylim=(0, 65))
ax.axis("off")
ink, blue, green = "#20364A", "#195DA0", "#006959"


def node(x, y, w, title, first, second, bg, fg):
    ax.add_patch(FancyBboxPatch((x, y), w, 21, boxstyle="round,pad=0,rounding_size=1.7",
                                linewidth=0, facecolor=bg))
    ax.text(x + 3, y + 15, title, color=fg, fontsize=8, fontweight="bold")
    ax.text(x + 3, y + 9, first, color=ink)
    ax.text(x + 3, y + 4, second, color=ink)


node(1, 22, 41, "Native counts", "Cells × genes", "Unique Ensembl IDs", "#EFF3F6", ink)
node(50, 39, 73, f"Window ensemble   /   {len(core):,} genes",
     "93 windows + 65 other features", "Mean margin across 16 frozen fits", "#EBF3FC", blue)
node(50, 5, 73, f"Lineage rule   /   {len(panel)} markers",
     "Veto only for a single strong immune,",
     "endothelial or stromal programme", "#E4F4ED", green)
node(131, 22, 48, "Positive call", "Mean margin > 0", "and no lineage veto", "#EFF3F6", ink)
for y, colour in [(49.5, blue), (15.5, green)]:
    for x1, x2, a, b in [(42, 50, 32.5, y), (123, 131, y, 32.5)]:
        mid = (x1 + x2) / 2
        ax.plot([x1, mid, mid], [a, a, b], color=colour, linewidth=0.8)
        ax.annotate("", xy=(x2, b), xytext=(mid, b),
                    arrowprops=dict(arrowstyle="-|>", lw=0.8, color=colour, shrinkA=0, shrinkB=0))
ax.text(86.5, 32.5, f"{len(core & panel)} shared genes   +   {len(panel - core)} extra markers",
        ha="center", va="center", color=ink, fontsize=7)
ax.text(2, 8, "Missing score genes\nor zero core total → NA", color=blue, fontsize=7, linespacing=1.45)
ax.text(132, 8, "Incomplete marker set\n→ no veto", color=green, fontsize=7, linespacing=1.45)
fig.canvas.draw()
if __name__ == "__main__":
    fig.savefig(folder / "workflow.pdf")
    svg = folder / "workflow.svg"
    fig.savefig(svg)
    svg.write_text("".join(line.rstrip() + "\n" for line in svg.read_text().splitlines()))
    fig.savefig(folder / "workflow.png", dpi=300)
