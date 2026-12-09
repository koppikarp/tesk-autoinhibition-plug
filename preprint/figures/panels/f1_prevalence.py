"""Figure 1, Panel C: Prevalence of V[NS]P[FY] plug and 14-3-3 motif across 2,924 homologs."""
import json
import numpy as np
from style import PAL, RES_DIR


def draw(fig):
    d2 = json.loads((RES_DIR / "02_evolution_and_sdrs.json").read_text())
    st = d2["uniprot_ortholog_stats"]
    ax = fig.add_subplot(111)

    keys = ["TESK1", "TESK2", "LIMK1", "LIMK2", "INV_TESK"]
    labels = [f"{k.replace('INV_TESK', 'Inv. TESK')}\n(n={st[k]['total']})" for k in keys]
    vnp = [100.0 * st[k]["has_vnpf"] / st[k]["total"] for k in keys]
    s14 = [100.0 * st[k]["has_1433"] / st[k]["total"] for k in keys]
    both = [100.0 * st[k]["has_both"] / st[k]["total"] for k in keys]

    x = np.arange(len(keys))
    w = 0.25
    ax.bar(x - w, vnp, w, color=PAL["red"], edgecolor=PAL["ink"], lw=0.45, label=r"V[NS]P[FY] plug")
    ax.bar(x, s14, w, color=PAL["green"], edgecolor=PAL["ink"], lw=0.45, label=r"14-3-3 RxxSxP")
    ax.bar(x + w, both, w, color=PAL["blue"], edgecolor=PAL["ink"], lw=0.45, label="Both motifs")

    for i, val in enumerate(vnp):
        dx = -0.05 if i == 1 else 0.0
        ax.text(x[i] - w + dx, val + 1.8, f"{val:.0f}%", ha="center", va="bottom", fontsize=5.8, color=PAL["ink"])
    for i, val in enumerate(both):
        if val > 0:
            dx = 0.09 if i in (0, 1, 4) else 0.0
            ax.text(x[i] + w + dx, val + 1.8, f"{val:.0f}%", ha="center", va="bottom", fontsize=5.8, color=PAL["ink"])

    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=6.8)
    ax.set_ylim(0, 114)
    ax.set_ylabel("UniProt homologs (%)", fontsize=7.5)
    ax.set_title("Lineage co-retention vs LIMK1/2", fontsize=8.0, fontweight="bold", pad=5)
    ax.legend(loc="upper right", frameon=False, fontsize=6.8)
