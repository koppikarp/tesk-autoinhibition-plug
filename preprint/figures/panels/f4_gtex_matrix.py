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

    ax = fig.add_subplot(111)
    ax.spines["top"].set_visible(True)
    ax.spines["right"].set_visible(True)
    im = ax.imshow(mat, cmap="RdBu_r", vmin=-0.5, vmax=1.0)
    cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cb.set_label(r"Pearson $r$, $\log_2(1+\mathrm{TPM})$", fontsize=7.0, color=PAL["ink"])
    cb.ax.tick_params(labelsize=6.4, colors=PAL["ink"])

    for i in range(len(genes)):
        for j in range(len(genes)):
            val = mat[i, j]
            ax.text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=5.2,
                    color=PAL["white"] if val > 0.65 else PAL["ink"])

    ax.set_xticks(range(len(genes)))
    ax.set_xticklabels(genes, rotation=45, ha="right", fontsize=6.3, family="monospace")
    ax.set_yticks(range(len(genes)))
    ax.set_yticklabels(genes, fontsize=6.3, family="monospace")
    ax.set_title("GTEx 54-tissue co-expression", fontsize=8.0, fontweight="bold", pad=5)
