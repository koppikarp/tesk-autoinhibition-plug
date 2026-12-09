"""Figure 4, Panel C: Equilibrated (50-250 ns) bound-state occupancy (<4.0 A) across 6 MD systems."""
import json
import numpy as np
from style import PAL, RES_DIR


def draw(fig):
    d6 = json.loads((RES_DIR / "06_biowulf_md_analysis.json").read_text())
    summ = d6["summary"]
    reps = d6["replicates"]
    p_wt_nfr = d6["welch_tests"]["T2_WT_vs_NFR_AAA_bound_lt4A_p"]
    ax = fig.add_subplot(111)

    order = [
        ("T2_A404V", "T2 A404V", PAL["green"]),
        ("T2_WT", "T2 WT", PAL["blue"]),
        ("T2_F402A", "T2 F402A", PAL["orange"]),
        ("T2_NFR_AAA", "T2 NFR>AAA", PAL["red"]),
        ("T1_WT", "T1 WT", PAL["purple"]),
        ("T1_R384W", "T1 R384W", PAL["gray"]),
    ]
    x = np.arange(len(order))
    means = [summ[k]["plug_bound_lt4A_pct_mean"] for k, _, _ in order]
    cols = [c for _, _, c in order]

    ax.bar(x, means, 0.58, color=cols, alpha=0.82, edgecolor=PAL["ink"], lw=0.55, zorder=2)
    for i, (k, _, _) in enumerate(order):
        rvals = [r["plug_bound_lt4A_pct"] for r in reps if r["variant"] == k]
        jit = np.linspace(-0.14, 0.14, len(rvals))
        ax.scatter(i + jit, rvals, s=16, color=PAL["white"], edgecolor=PAL["ink"], lw=0.7, zorder=4)
        ax.text(i, max(means[i], max(rvals)) + 3.0, f"{means[i]:.1f}%", ha="center", va="bottom",
                fontsize=6.3, fontweight="bold", color=PAL["ink"])

    # Welch p-value bracket between T2_WT (x=1) and T2_NFR_AAA (x=3)
    y_br = 113
    ax.plot([1, 1, 3, 3], [y_br - 3, y_br, y_br, y_br - 3], color=PAL["ink"], lw=0.75)
    ax.text(2, y_br + 1.5, f"Welch $p = {p_wt_nfr:.1e}$", ha="center", va="bottom", fontsize=6.4, color=PAL["ink"])

    ax.set_xticks(x)
    ax.set_xticklabels([lbl for _, lbl, _ in order], rotation=28, ha="right", fontsize=6.5, family="monospace")
    ax.set_ylim(0, 127)
    ax.set_ylabel(r"Bound occupancy ($<4.0\,\mathrm{\AA}$, %)", fontsize=7.5)
    ax.set_title("Equilibrated cleft retention (50–250 ns)", fontsize=8.0, fontweight="bold", pad=5)
