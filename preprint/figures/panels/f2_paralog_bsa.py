"""Figure 2, Panel B: N-terminal sub-Angstrom TESK1 vs TESK2 plug superposition and BSA/Cofilin metrics."""
import json
from matplotlib.patches import Rectangle
from style import PAL, RES_DIR


def draw(fig):
    d3 = json.loads((RES_DIR / "03_structural_and_esmfold.json").read_text())
    vnp = d3["vnp_cleft_aligned_ca_dists"][:19]
    ax = fig.add_subplot(111)

    lbls = [f"{r[1]}{r[0]}/{r[3]}{r[2]}" for r in vnp]
    dists = [r[4] for r in vnp]
    cols = [PAL["red"] if d < 2.0 else PAL["gray"] for d in dists]

    ax.bar(range(len(lbls)), dists, color=cols, edgecolor=PAL["ink"], lw=0.45)
    ax.axhline(1.5, color=PAL["green"], ls="--", lw=0.8)
    ax.set_xticks(range(len(lbls)))
    ax.set_xticklabels(lbls, rotation=55, ha="right", fontsize=5.4, family="monospace")
    ax.set_ylim(0, 17.5)
    ax.set_ylabel(r"Aligned $\mathrm{C}\alpha$ distance ($\mathrm{\AA}$)", fontsize=7.5)
    ax.set_title("Paralog cleft pose match & steric blockade", fontsize=8.0, fontweight="bold", pad=5)

    # Crisp white inset with black border containing concise numerical facts only
    bsa1 = d3["bsa"]["TESK1"]["bsa_A2"]
    bsa2 = d3["bsa"]["TESK2"]["bsa_A2"]
    ncof = len(d3["cofilin_clashed_residues"])
    ax.text(0.03, 0.94,
            f"TESK1 BSA: {bsa1:.0f} $\\mathrm{{\\AA}}^2$ | TESK2: {bsa2:.0f} $\\mathrm{{\\AA}}^2$\n"
            f"5HVK Cofilin clashes: {ncof} res (min {d3['cofilin_min_dist']} $\\mathrm{{\\AA}}$)",
            transform=ax.transAxes, va="top", ha="left", fontsize=6.6, color=PAL["ink"],
            bbox=dict(boxstyle="square,pad=0.35", fc=PAL["white"], ec=PAL["ink"], lw=0.6))
