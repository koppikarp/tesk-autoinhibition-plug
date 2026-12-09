"""Figure 1, Panel A: Domain architecture of human TESK1/TESK2, lancelet TESK2, and LIMK1."""
from matplotlib.patches import FancyBboxPatch
from style import PAL


def _box(ax, x, y, w, h, fc, ec=PAL["ink"], lw=0.65, r=0.04, zorder=3):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}",
                                facecolor=fc, edgecolor=ec, linewidth=lw, zorder=zorder))


def draw(fig):
    ax = fig.add_subplot(111)
    ax.set_xlim(-15, 700)
    ax.set_ylim(-0.65, 3.85)
    ax.invert_yaxis()
    ax.spines["left"].set_visible(False)
    ax.set_yticks([])

    tracks = [
        ("Human TESK1 (Q15569, 626 aa)", 626, [
            (1, 52, "", PAL["white"]),
            (53, 316, "Kinase", PAL["blue"]),
            (378, 396, "", PAL["red"]),
            (435, 441, "", PAL["green"]),
            (446, 626, "Pro-rich (SPRED1)", PAL["blue_lt"]),
        ]),
        ("Human TESK2 (Q96S53, 571 aa)", 571, [
            (1, 48, "", PAL["white"]),
            (49, 313, "Kinase", PAL["blue"]),
            (399, 417, "", PAL["red"]),
            (454, 460, "", PAL["green"]),
            (465, 571, "Pro-rich", PAL["blue_lt"]),
        ]),
        ("Lancelet TESK2 (A0A8J9YXQ4, >550 Myr)", 664, [
            (53, 317, "Kinase", PAL["blue"]),
            (428, 446, "", PAL["red"]),
        ]),
        ("Human LIMK1 (P53667, 647 aa, negative control)", 647, [
            (20, 140, "LIM1/2", PAL["purple_lt"]),
            (160, 250, "PDZ", PAL["purple_lt"]),
            (339, 604, "Kinase", PAL["purple"]),
        ]),
    ]

    for y, (lbl, L, blks) in enumerate(tracks):
        ax.plot([1, L], [y, y], color=PAL["ink"], lw=1.1, zorder=1)
        ax.text(0, y - 0.23, lbl, ha="left", va="bottom", fontsize=6.8, fontweight="bold", color=PAL["ink"])
        for s, e, nm, col in blks:
            w = max(14, e - s)
            _box(ax, s, y - 0.14, w, 0.28, fc=col, ec=PAL["ink"], lw=0.65, r=0.04)
            if w >= 55 and nm:
                txt_col = PAL["white"] if col in (PAL["blue"], PAL["purple"]) else PAL["ink"]
                fsize = 5.6 if len(nm) > 10 else 6.6
                ax.text(s + w / 2, y, nm, ha="center", va="center", fontsize=fsize, fontweight="bold", color=txt_col, zorder=4)

    ax.annotate("Plug", xy=(387, -0.14), xytext=(387, -0.42),
                ha="center", va="bottom", fontsize=6.4, color=PAL["red"], fontweight="bold",
                arrowprops=dict(arrowstyle="->", color=PAL["red"], lw=0.7))
    ax.annotate("pSer437 (rat S439)", xy=(438, 0.14), xytext=(530, 0.42),
                ha="center", fontsize=6.2, color=PAL["ink"],
                arrowprops=dict(arrowstyle="->", color=PAL["green"], lw=0.7))
    ax.annotate("Plug", xy=(408, 0.86), xytext=(408, 0.56),
                ha="center", va="bottom", fontsize=6.4, color=PAL["red"], fontweight="bold",
                arrowprops=dict(arrowstyle="->", color=PAL["red"], lw=0.7))
    ax.annotate(r"$\Delta$C (~10$\times$)", xy=(345, 1.03), xytext=(345, 1.35),
                ha="center", va="center", fontsize=6.4, color=PAL["red"], fontweight="bold",
                arrowprops=dict(arrowstyle="->", color=PAL["red"], lw=0.7))
    ax.annotate("pSer456", xy=(457, 1.14), xytext=(530, 1.40),
                ha="center", fontsize=6.2, color=PAL["ink"],
                arrowprops=dict(arrowstyle="->", color=PAL["green"], lw=0.7))
    ax.text(437, 2.34, "Plug (no 14-3-3 motif)", ha="center", va="center", fontsize=6.3, style="italic", color=PAL["ink"])

    ax.set_xlabel("Amino acid position", fontsize=7.5)
    ax.set_title("Domain architecture & autoinhibitory plug", fontsize=8.0, fontweight="bold", pad=5)
