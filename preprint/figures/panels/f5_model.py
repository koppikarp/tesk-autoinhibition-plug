"""Figure 5, Panel B: Paralog-differentiated two-tier autoinhibition model."""
from matplotlib.patches import FancyBboxPatch
from style import PAL


def draw(fig):
    ax = fig.add_subplot(111)
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 40)
    ax.axis("off")

    states = [
        (0.0, 30.2, "1. TESK2: Tight Bipartite Lock", PAL["blue_lt"], [
            r"$\bullet$ Both halves stay locked (92.9% $<4\,\mathrm{\AA}$)",
            r"$\bullet$ GGKIKFFD anchors HRDL D176 (1.04 $\mathrm{\AA}$)",
            r"$\bullet$ Benign A404V preserved (99.6% bound)",
            r"$\bullet$ N400A/F402A/R405A releases (11.5%)",
        ]),
        (34.9, 65.1, r"2. TESK1: Dynamic Plug + 14-3-3$\beta$", PAL["green_lt"], [
            r"$\bullet$ GGKIKLLD more flexible (3.40 $\mathrm{\AA}$ RMSF)",
            r"$\bullet$ Relies on 14-3-3$\beta$ pSer437 clamp",
            r"$\bullet$ R384W does not release isolated plug",
            r"$\bullet$ Integrin signaling releases 14-3-3$\beta$",
        ]),
        (69.8, 100.0, "3. Constitutively Hyperactive", PAL["red_lt"], [
            r"$\bullet$ Toshima $\Delta$C deletes plug (~10$\times$ active)",
            r"$\bullet$ TCGA truncs: N370Tfs*6, R377*, H353fs",
            r"$\bullet$ Occludes Cofilin-1 (30 res, 0.36 $\mathrm{\AA}$)",
            r"$\bullet$ Substrate cleft permanently exposed",
        ]),
    ]

    for x0, x1, hdr, hdr_fc, bullets in states:
        ax.add_patch(FancyBboxPatch((x0, 2.5), x1 - x0, 33.5, boxstyle="round,pad=0,rounding_size=0.8",
                                    facecolor=PAL["white"], edgecolor=PAL["ink"], linewidth=0.85, zorder=1))
        ax.add_patch(FancyBboxPatch((x0, 29.0), x1 - x0, 7.0, boxstyle="round,pad=0,rounding_size=0.8",
                                    facecolor=hdr_fc, edgecolor=PAL["ink"], linewidth=0.85, zorder=2))
        ax.text((x0 + x1) / 2, 32.5, hdr, ha="center", va="center", fontsize=7.2, fontweight="bold", color=PAL["ink"], zorder=3)
        for bi, line in enumerate(bullets):
            ax.text(x0 + 1.3, 24.5 - bi * 5.6, line, ha="left", va="center", fontsize=6.2, color=PAL["ink"], zorder=3)

    ax.annotate("", xy=(34.4, 19.5), xytext=(30.7, 19.5), arrowprops=dict(arrowstyle="<->", lw=1.2, color=PAL["green"]))
    ax.annotate("", xy=(69.3, 19.5), xytext=(65.6, 19.5), arrowprops=dict(arrowstyle="->", lw=1.2, color=PAL["red"]))
    ax.set_title("Paralog-differentiated two-tier autoinhibition model explaining Toshima et al. (2001)",
                 fontsize=8.0, fontweight="bold", pad=4)
