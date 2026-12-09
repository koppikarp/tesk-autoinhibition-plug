"""Figure 2, Panel D: TESK-vs-LIMK SDR divergence vs plug proximity."""
import json
from style import PAL, RES_DIR


def draw(fig):
    d2 = json.loads((RES_DIR / "02_evolution_and_sdrs.json").read_text())
    sdrs = d2["sdr_rows"]
    sf = d2["sdr_fisher"]
    ax = fig.add_subplot(111)

    ds = [r["d_plug"] for r in sdrs]
    jsds = [r["jsd"] for r in sdrs]
    cols = [PAL["red"] if (r["is_sdr"] and r["near_plug_5A"]) else (PAL["blue"] if r["is_sdr"] else PAL["gray_lt"]) for r in sdrs]
    sizes = [24 if (r["is_sdr"] and r["near_plug_5A"]) else (12 if r["is_sdr"] else 8) for r in sdrs]

    ax.scatter(ds, jsds, c=cols, s=sizes, edgecolors="none", zorder=2)
    ax.axvline(5.0, color=PAL["gray"], ls="--", lw=0.8, zorder=1)
    ax.axhline(0.75, color=PAL["gray"], ls=":", lw=0.8, zorder=1)

    anchors = [
        (179, r"K179 (2.61 $\mathrm{\AA}$)", (8.2, 0.72)),
        (220, r"S220 (2.67 $\mathrm{\AA}$)", (8.2, 0.59)),
        (270, r"D270 (2.72 $\mathrm{\AA}$)", (8.2, 0.46)),
        (230, r"R230 (4.12 $\mathrm{\AA}$)", (8.2, 0.33)),
    ]
    for r1, txt, xypos in anchors:
        hits = [r for r in sdrs if r["r_tesk1"] == r1]
        if hits:
            h = hits[0]
            ax.annotate(txt, xy=(h["d_plug"], h["jsd"]), xytext=xypos,
                        ha="left", va="center", fontsize=6.4, fontweight="bold", color=PAL["ink"],
                        arrowprops=dict(arrowstyle="->", color=PAL["red"], lw=0.7))

    ax.text(0.97, 0.05,
            f"SDR $\\leq 5\\,\\mathrm{{\\AA}}$: {sf['near_sdr']}/{sf['near_tot']} vs {sf['far_sdr']}/{sf['far_tot']}\n"
            f"OR = {sf['odds_ratio']:.2f}, two-sided Fisher $p = {sf['p_value']:.2f}$",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=6.5, color=PAL["ink"],
            bbox=dict(boxstyle="square,pad=0.35", fc=PAL["white"], ec=PAL["ink"], lw=0.6))

    ax.set_ylim(-0.04, 1.15)
    ax.set_xlabel(r"Min distance from plug ($\mathrm{\AA}$)", fontsize=7.5)
    ax.set_ylabel("TESK vs LIMK JSD", fontsize=7.5)
    ax.set_title("Switched SDR anchors on shared cleft", fontsize=8.0, fontweight="bold", pad=5)
