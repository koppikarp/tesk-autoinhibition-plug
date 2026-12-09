"""Figure 4, Panel C: Minimalist 3-state two-tier cis-autoinhibition and 14-3-3 switch model."""
from matplotlib.patches import FancyBboxPatch
from style import PAL


def draw(fig):
    ax = fig.add_subplot(111)
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 40)
    ax.axis("off")

    states = [
        (0.0, 29.8, "1. Basal Autoinhibited State", PAL["red_lt"], [
            r"$\bullet$ VNPFSxR[E/Q]DL sits in cleft",
            r"$\bullet$ BSA: 832–900 $\mathrm{\AA}^2$ (30 Cofilin res)",
            r"$\bullet$ K414/D396 locks HRDLTSK loop",
            r"$\bullet$ Conserved $>550$ Myr in chordates",
        ]),
        (35.1, 64.9, r"2. Phospho-14-3-3$\beta$ Switch", PAL["green_lt"], [
            r"$\bullet$ Binds pSer437 (T1) / pSer456 (T2)",
            r"$\bullet$ Positioned ~40 aa past plug",
            r"$\bullet$ Integrin signaling releases clamp",
            r"$\bullet$ Acquired post-cephalochordate",
        ]),
        (70.2, 100.0, "3. Constitutively Hyperactive", PAL["blue_lt"], [
            r"$\bullet$ Toshima $\Delta$C deletes plug (~10$\times$)",
            r"$\bullet$ TCGA: N370Tfs*6, R377*, H353fs",
            r"$\bullet$ Missense: R384W, R388S, R405H",
            r"$\bullet$ Substrate cleft remains open",
        ]),
    ]

    for x0, x1, hdr, hdr_fc, bullets in states:
        ax.add_patch(FancyBboxPatch((x0, 2.5), x1 - x0, 33.5, boxstyle="round,pad=0,rounding_size=0.8",
                                    facecolor=PAL["white"], edgecolor=PAL["ink"], linewidth=0.85, zorder=1))
        ax.add_patch(FancyBboxPatch((x0, 29.0), x1 - x0, 7.0, boxstyle="round,pad=0,rounding_size=0.8",
                                    facecolor=hdr_fc, edgecolor=PAL["ink"], linewidth=0.85, zorder=2))
        ax.text((x0 + x1) / 2, 32.5, hdr, ha="center", va="center", fontsize=7.3, fontweight="bold", color=PAL["ink"], zorder=3)
        for bi, line in enumerate(bullets):
            ax.text(x0 + 1.3, 24.5 - bi * 5.6, line, ha="left", va="center", fontsize=6.3, color=PAL["ink"], zorder=3)

    ax.annotate("", xy=(34.6, 19.5), xytext=(30.3, 19.5), arrowprops=dict(arrowstyle="<->", lw=1.3, color=PAL["green"]))
    ax.annotate("", xy=(69.7, 19.5), xytext=(65.4, 19.5), arrowprops=dict(arrowstyle="->", lw=1.3, color=PAL["red"]))
    ax.set_title("Two-tier autoinhibition model explaining Toshima et al. (2001)", fontsize=8.0, fontweight="bold", pad=4)
