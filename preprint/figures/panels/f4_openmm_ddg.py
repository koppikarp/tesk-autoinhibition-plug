"""Figure 4, Panel A: OpenMM AMBER ff14SB + GBn2 single-trajectory MM-GBSA ddG scan."""
import json
import numpy as np
from style import PAL, RES_DIR


def draw(fig):
    d5 = json.loads((RES_DIR / "05_physics_ddg.json").read_text())
    ax = fig.add_subplot(111)

    t2m = d5["TESK2"]["mutants"]
    t1m = d5["TESK1"]["mutants"]
    lbls = [f"T2 {m['label'].split()[0]}" for m in t2m] + [f"T1 {m['label'].split()[0]}" for m in t1m]
    vals = [m["ddG"] for m in t2m] + [m["ddG"] for m in t1m]

    cols = []
    for lbl, v in zip(lbls, vals):
        if any(c in lbl for c in ("P397A", "T376A", "A404V", "V378I")):
            cols.append(PAL["gray"])
        elif any(c in lbl for c in ("S403D", "S382D")):
            cols.append(PAL["green"])
        elif v > 2.0:
            cols.append(PAL["red"])
        else:
            cols.append(PAL["blue"])

    y = np.arange(len(lbls))
    ax.barh(y, vals, color=cols, edgecolor=PAL["ink"], lw=0.45)
    ax.axvline(0, color=PAL["ink"], lw=0.8)

    for i, v in enumerate(vals):
        ax.text(v + (0.45 if v >= 0 else -0.45), i, f"{v:+.1f}", va="center",
                ha="left" if v >= 0 else "right", fontsize=6.0, color=PAL["ink"])

    ax.text(0.97, 0.04,
            f"WT $\\Delta E_{{\\mathrm{{bind}}}}$:\nTESK2 = {d5['TESK2']['wt_dE_bind']}\nTESK1 = {d5['TESK1']['wt_dE_bind']} kcal/mol",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=6.3, color=PAL["ink"],
            bbox=dict(boxstyle="square,pad=0.32", fc=PAL["white"], ec=PAL["ink"], lw=0.6))

    ax.set_yticks(y)
    ax.set_yticklabels(lbls, fontsize=6.2, family="monospace")
    ax.invert_yaxis()
    ax.set_xlim(-5.0, 22.5)
    ax.set_xlabel(r"Destabilization $\Delta\Delta G$ (kcal/mol)", fontsize=7.5)
    ax.set_title(r"OpenMM ff14SB + GBn2 $\Delta\Delta G$ scan", fontsize=8.0, fontweight="bold", pad=5)
