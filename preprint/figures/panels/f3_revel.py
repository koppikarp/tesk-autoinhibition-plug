"""Figure 3, Panel B: Ensembl VEP REVEL pathogenicity peak across TESK1/2 plug vs flanks."""
import json
from style import PAL, RES_DIR


def draw(fig):
    vep = json.loads((RES_DIR / "04_genetics_vep_cancer_gtex.json").read_text())["vep"]
    ax = fig.add_subplot(111)

    ax.axvspan(-9.5, 9.5, color=PAL["red_lt"], zorder=0)
    ax.axvline(-9.5, color=PAL["red"], lw=0.5, ls=":", zorder=1)
    ax.axvline(9.5, color=PAL["red"], lw=0.5, ls=":", zorder=1)
    ax.axvspan(45.5, 66, color=PAL["green_lt"], zorder=0)
    ax.axvline(43.5, color=PAL["orange"], lw=0.65, ls="--", zorder=1)
    ax.axvline(45.5, color=PAL["blue"], lw=0.65, ls="--", zorder=1)
    ax.text(55.8, 0.89, "14-3-3 &\ntail (excl.)", ha="center", va="top", fontsize=5.5, color=PAL["ink"], zorder=3)

    for gene, prng, col in [("TESK1", (378, 396), PAL["blue"]), ("TESK2", (399, 417), PAL["orange"])]:
        ctr = 0.5 * (prng[0] + prng[1])
        pts = [p for p in vep[gene]["points"] if p.get("revel") is not None]
        xs = [p["pos"] - ctr for p in pts]
        ys = [p["revel"] for p in pts]
        lbl = f"{gene} ($p = {vep[gene]['p_revel']:.1e}$)"
        ax.scatter(xs, ys, s=11, color=col, alpha=0.72, edgecolors="none", label=lbl, zorder=2)

    ax.set_xlim(-90, 66)
    ax.set_ylim(0.0, 0.92)
    ax.set_xlabel("Residue offset from plug center (aa)", fontsize=7.5)
    ax.set_ylabel("REVEL pathogenicity score", fontsize=7.5)
    ax.set_title("VEP REVEL peak over plug core", fontsize=8.0, fontweight="bold", pad=5)
    ax.legend(loc="upper left", frameon=False, fontsize=6.6, markerscale=1.2)
