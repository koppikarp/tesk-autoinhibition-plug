"""Figure 2, Panel C: Zero-MSA single-sequence ESMFold docking and negative controls."""
import json
import numpy as np
from style import PAL, RES_DIR


def draw(fig):
    d3 = json.loads((RES_DIR / "03_structural_and_esmfold.json").read_text())["esmfold_tests"]
    ax = fig.add_subplot(111)

    order = [
        ("Frog_TESK2", "Frog TESK2 WT"),
        ("Human_TESK2_40_435_WT", "Human TESK2 WT"),
        ("Human_TESK2_40_435_S403D", "Human TESK2 S403D"),
        ("Human_TESK2_40_435_NFR_AAA", "TESK2 NFR>AAA"),
        ("NegCtrl_LIMK1_natTESK2_plug", "LIMK1+TESK2 plug"),
        ("Zebrafish_TESK2", "Zebrafish TESK2"),
        ("Chicken_TESK1", "Chicken TESK1"),
        ("Human_TESK1_45_420_WT", "Human TESK1 WT"),
    ]
    lbls, means, mins, cols = [], [], [], []
    for k, nm in order:
        if k in d3:
            m = d3[k]["plug_mean_ca_dist_vs_af"]
            mn = d3[k]["plug_min_ca_dist_vs_af"]
            lbls.append(nm)
            means.append(m)
            mins.append(mn)
            cols.append(PAL["green"] if m < 8.5 else (PAL["red"] if "NFR" in k or "LIMK1" in k else PAL["gray"]))

    y = np.arange(len(lbls))
    ax.barh(y - 0.18, means, 0.34, color=cols, edgecolor=PAL["ink"], lw=0.45, label="Mean plug dist")
    ax.barh(y + 0.18, mins, 0.34, color=PAL["blue_lt"], edgecolor=PAL["ink"], lw=0.45, label="Min plug dist")
    ax.axvline(8.0, color=PAL["red"], ls="--", lw=0.8, label=r"Docked ($<8\,\mathrm{\AA}$)")

    for i, val in enumerate(means):
        tx = max(val + 0.7, 8.5) if val < 8.3 else val + 0.7
        ax.text(tx, y[i] - 0.18, f"{val:.1f}", va="center", ha="left", fontsize=6.4, color=PAL["ink"])

    ax.set_yticks(y)
    ax.set_yticklabels(lbls, fontsize=6.6)
    ax.invert_yaxis()
    ax.set_xlim(0, 46)
    ax.set_xlabel(r"Plug $\mathrm{C}\alpha$ deviation vs AFDB ($\mathrm{\AA}$)", fontsize=7.5)
    ax.set_title("Single-sequence ESMFold docking", fontsize=8.0, fontweight="bold", pad=5)
    ax.legend(loc="upper right", frameon=False, fontsize=6.5)
