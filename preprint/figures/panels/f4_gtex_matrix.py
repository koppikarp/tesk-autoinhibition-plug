"""Figure 4, Panel B: GTEx v8 54-tissue pathway co-expression matrix on log2(1 + TPM)."""
import json
import math
import numpy as np
from style import PAL, DATA_DIR


def draw(fig):
    genes = ["TESK1", "TESK2", "CFL1", "CFL2", "YWHAB", "YWHAE", "YWHAG", "SPRED1", "PARVA", "LIMK1", "LIMK2"]
    vecs = {}
    for g in genes:
        raw = json.loads((DATA_DIR / f"gtex_med_{g}.json").read_text())["data"]
        vecs[g] = {row["tissueSiteDetailId"]: math.log2(1.0 + row["median"]) for row in raw}

    tissues = sorted(set.intersection(*(set(vecs[g].keys()) for g in genes)))
    mat = np.zeros((len(genes), len(genes)))
    for i, g1 in enumerate(genes):
        v1 = np.array([vecs[g1][t] for t in tissues])
        for j, g2 in enumerate(genes):
            v2 = np.array([vecs[g2][t] for t in tissues])
            mat[i, j] = np.corrcoef(v1, v2)[0, 1]

    # Panel box is 171 mm x 94 mm; size the square heatmap explicitly and center visually
    hm_w = 74.0 / 171.0
    hm_h = 74.0 / 94.0
    hm_left = 45.5 / 171.0
    hm_bottom = 13.0 / 94.0

    ax = fig.add_axes([hm_left, hm_bottom, hm_w, hm_h])
    ax.spines["top"].set_visible(True)
    ax.spines["right"].set_visible(True)
    im = ax.imshow(mat, cmap="RdBu_r", vmin=-0.5, vmax=1.0)

    cb_left = (45.5 + 74.0 + 3.0) / 171.0
    cb_w = 3.5 / 171.0
    cax = fig.add_axes([cb_left, hm_bottom, cb_w, hm_h])
    cb = fig.colorbar(im, cax=cax)
    cb.set_label(r"Pearson $r$, $\log_2(1+\mathrm{TPM})$", fontsize=7.2, color=PAL["ink"])
    cb.ax.tick_params(labelsize=6.8, colors=PAL["ink"])

    for i in range(len(genes)):
        for j in range(len(genes)):
            val = mat[i, j]
            ax.text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=6.6,
                    color=PAL["white"] if (val > 0.65 or val < -0.35) else PAL["ink"])

    ax.set_xticks(range(len(genes)))
    ax.set_xticklabels(genes, rotation=45, ha="right", fontsize=7.0, family="monospace")
    ax.set_yticks(range(len(genes)))
    ax.set_yticklabels(genes, fontsize=7.0, family="monospace")
    ax.set_title("GTEx 54-tissue co-expression", fontsize=8.2, fontweight="bold", pad=6)
