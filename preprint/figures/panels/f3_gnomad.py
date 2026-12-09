"""Figure 3, Panel A: gnomAD v4 regional missense allele counts across TESK1/2 vs LIMK1."""
import json
import numpy as np
from style import PAL, RES_DIR


def draw(fig):
    d4 = json.loads((RES_DIR / "04_genetics_vep_cancer_gtex.json").read_text())["gnomad"]
    ax = fig.add_subplot(111)

    bars = [
        ("T1 Core", d4["TESK1"]["regions"]["Core"]["mean_ac"], PAL["blue"]),
        ("T1 Link", d4["TESK1"]["regions"]["Linker"]["mean_ac"], PAL["gray"]),
        ("T1 Plug", d4["TESK1"]["regions"]["Plug"]["mean_ac"], PAL["red"]),
        ("T1 Tail", d4["TESK1"]["regions"]["ProTail"]["mean_ac"], PAL["gray_lt"]),
        ("T2 Core", d4["TESK2"]["regions"]["Core"]["mean_ac"], PAL["blue"]),
        ("T2 Link", d4["TESK2"]["regions"]["Linker"]["mean_ac"], PAL["gray"]),
        ("T2 Plug", d4["TESK2"]["regions"]["Plug"]["mean_ac"], PAL["red"]),
        ("T2 Tail", d4["TESK2"]["regions"]["ProTail"]["mean_ac"], PAL["gray_lt"]),
        ("L1 Core", d4["LIMK1"]["regions"]["Core"]["mean_ac"], PAL["purple"]),
        ("L1 Tail", d4["LIMK1"]["regions"]["Tail"]["mean_ac"], PAL["gray_lt"]),
    ]
    x = np.arange(len(bars))
    vals = [b[1] for b in bars]
    cols = [b[2] for b in bars]

    ax.bar(x, vals, color=cols, edgecolor=PAL["ink"], lw=0.45)
    for i, v in enumerate(vals):
        is_plug = "Plug" in bars[i][0]
        ax.text(i, v + 3.0, f"{v:.1f}", ha="center", va="bottom",
                fontsize=6.3, fontweight="bold" if is_plug else "normal", color=PAL["ink"])

    p1 = d4["TESK1"]["regions"]["stats_vs_controls"]["mw_plug_vs_linker_p"]
    p2 = d4["TESK2"]["regions"]["stats_vs_controls"]["mw_plug_vs_linker_p"]
    ax.text(0.97, 0.94,
            f"Plug vs Linker MW-U:\nTESK1 $p = {p1:.2e}$\nTESK2 $p = {p2:.2e}$",
            transform=ax.transAxes, va="top", ha="right", fontsize=6.5, color=PAL["ink"],
            bbox=dict(boxstyle="square,pad=0.35", fc=PAL["white"], ec=PAL["ink"], lw=0.6))

    ax.set_xticks(x)
    ax.set_xticklabels([b[0] for b in bars], rotation=35, ha="right", fontsize=6.5)
    ax.set_ylim(0, 192)
    ax.set_ylabel("Mean missense AC / residue", fontsize=7.5)
    ax.set_title("gnomAD v4 regional constraint", fontsize=8.0, fontweight="bold", pad=5)
