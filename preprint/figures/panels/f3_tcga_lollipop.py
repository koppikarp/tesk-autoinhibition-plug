"""Figure 3, Panel D: TCGA PanCan Atlas 2018 somatic mutations in TESK1 and TESK2."""
import json
from matplotlib.patches import Rectangle
from style import PAL, DATA_DIR


def draw(fig):
    c1 = json.loads((DATA_DIR / "cbio_TESK1.json").read_text())
    c2 = json.loads((DATA_DIR / "cbio_TESK2.json").read_text())
    ax = fig.add_subplot(111)
    ax.set_xlim(1, 645)
    ax.set_ylim(-0.42, 2.68)
    ax.spines["left"].set_visible(False)
    ax.set_yticks([])

    t1_off = {(368, True): (155, 2.22), (369, True): (155, 2.22), (370, True): (155, 2.22),
              (377, True): (280, 2.45), (384, False): (415, 2.45), (387, False): (480, 2.18), (388, False): (520, 1.90)}
    t2_off = {(353, True): (165, 0.98), (405, False): (345, 1.12), (411, False): (455, 1.16),
              (411, True): (518, 0.88), (412, True): (518, 0.88), (436, True): (545, 0.60)}

    for yb, title, raw, prng, krng, s14, L, offs in [
        (1.48, f"TESK1 (TCGA n={len(c1)})", c1, (378, 396), (53, 316), 437, 626, t1_off),
        (0.18, f"TESK2 (TCGA n={len(c2)})", c2, (399, 417), (49, 313), 456, 571, t2_off),
    ]:
        ax.add_patch(Rectangle((krng[0], yb - 0.055), krng[1] - krng[0], 0.11, fc=PAL["blue_lt"], ec=PAL["ink"], lw=0.45, zorder=2))
        ax.add_patch(Rectangle((prng[0], yb - 0.065), prng[1] - prng[0], 0.13, fc=PAL["red"], ec=PAL["ink"], lw=0.5, zorder=3))
        ax.plot([1, L], [yb, yb], color=PAL["ink"], lw=1.0, zorder=1)
        ax.text(4, yb - 0.13, title, va="top", ha="left", fontsize=7.0, fontweight="bold", color=PAL["ink"])

        counts = {}
        for m in raw:
            pos = m.get("proteinPosStart")
            if not pos or pos < 0:
                continue
            is_tr = m.get("mutationType") in ("Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins")
            in_p = prng[0] <= pos <= prng[1]
            counts[(pos, is_tr, in_p)] = counts.get((pos, is_tr, in_p), []) + [m.get("proteinChange", "")]

        for (pos, is_tr, in_p), chgs in counts.items():
            h = 0.16 + 0.09 * min(3, len(chgs))
            hit = in_p or (is_tr and krng[1] <= pos <= s14)
            col = PAL["red"] if hit else PAL["gray"]
            ax.plot([pos, pos], [yb + 0.055, yb + 0.055 + h], color=col, lw=0.8 if hit else 0.55, zorder=3 if hit else 2)
            ax.scatter([pos], [yb + 0.055 + h], color=col, marker="^" if is_tr else "o",
                       s=20 if hit else 7, zorder=4 if hit else 2)
            if hit:
                lbl = "/".join(sorted(set(chgs)))
                xy_t = offs.get((pos, is_tr), (pos + 20, yb + 0.45))
                ax.annotate(lbl, xy=(pos, yb + 0.055 + h), xytext=xy_t,
                            fontsize=6.2, family="monospace", fontweight="bold", color=PAL["ink"],
                            arrowprops=dict(arrowstyle="->", color=PAL["red"], lw=0.6))

    ax.set_xlabel("Residue position", fontsize=7.5)
    ax.set_title("TCGA somatic plug missense & truncations", fontsize=8.0, fontweight="bold", pad=5)
