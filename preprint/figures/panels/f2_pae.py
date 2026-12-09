"""Figure 2, Panel A: AlphaFold predicted aligned error (PAE) map for human TESK2."""
import json
import numpy as np
from matplotlib.patches import Rectangle
from style import PAL, TD_DIR


def draw(fig):
    pae = json.loads((TD_DIR / "AF-Q96S53-pae.json").read_text())[0]["predicted_aligned_error"]
    mat = np.array(pae)[138:470, 138:470]
    ax = fig.add_subplot(111)
    ax.spines["top"].set_visible(True)
    ax.spines["right"].set_visible(True)

    im = ax.imshow(mat, cmap="YlGnBu_r", vmin=0, vmax=30, origin="upper", extent=[139, 470, 470, 139])
    cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cb.set_label(r"PAE ($\mathrm{\AA}$)", fontsize=7.0, color=PAL["ink"])
    cb.ax.tick_params(labelsize=6.5, colors=PAL["ink"])

    ax.add_patch(Rectangle((399, 170), 19, 105, fill=False, ec=PAL["red"], lw=1.3))
    ax.add_patch(Rectangle((170, 399), 105, 19, fill=False, ec=PAL["red"], lw=1.3))
    ax.text(408, 162, "Plug", ha="center", va="bottom", fontsize=7.0, fontweight="bold", color=PAL["ink"],
            bbox=dict(boxstyle="square,pad=0.18", fc=PAL["white"], ec=PAL["red"], lw=0.65), zorder=5)

    ax.set_xlabel("Scored residue (TESK2)", fontsize=7.5)
    ax.set_ylabel("Aligned residue (TESK2)", fontsize=7.5)
    ax.set_title("AlphaFold PAE: C-lobe vs plug contact", fontsize=8.0, fontweight="bold", pad=5)
