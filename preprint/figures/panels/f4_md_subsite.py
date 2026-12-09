"""Figure 4, Panel D: Bipartite subsite RMSF (VNPFS..DL vs GGKIK..D) in explicit-solvent MD."""
import json
import numpy as np
from style import PAL, RES_DIR


def draw(fig):
    d6 = json.loads((RES_DIR / "06_biowulf_md_analysis.json").read_text())["subsite_rmsf_summary"]
    ax = fig.add_subplot(111)

    order = [
        ("T2_A404V", "T2 A404V"),
        ("T2_WT", "T2 WT"),
        ("T2_F402A", "T2 F402A"),
        ("T2_NFR_AAA", "T2 NFR>AAA"),
        ("T1_WT", "T1 WT"),
        ("T1_R384W", "T1 R384W"),
    ]
    x = np.arange(len(order))
    w = 0.34

    v_m = [d6[k]["vnpfs_dl_mean"] for k, _ in order]
    v_s = [d6[k]["vnpfs_dl_sd"] for k, _ in order]
    k_m = [d6[k]["ggkik_d_mean"] for k, _ in order]
    k_s = [d6[k]["ggkik_d_sd"] for k, _ in order]

    ax.bar(x - w / 2, v_m, w, yerr=v_s, capsize=2, color=PAL["orange"], edgecolor=PAL["ink"], lw=0.5,
           error_kw=dict(lw=0.6, ecolor=PAL["ink"]), label="N-half (VNPFS..DL)", zorder=2)
    ax.bar(x + w / 2, k_m, w, yerr=k_s, capsize=2, color=PAL["blue"], edgecolor=PAL["ink"], lw=0.5,
           error_kw=dict(lw=0.6, ecolor=PAL["ink"]), label="C-half (GGKIK..D)", zorder=2)

    ax.axvline(3.5, color=PAL["gray"], ls="--", lw=0.8, zorder=1)
    ax.text(1.5, 5.25, "TESK2 (GGKIKFFD)", ha="center", va="top", fontsize=6.4, fontweight="bold", color=PAL["ink"])
    ax.text(4.5, 5.25, "TESK1 (GGKIKLLD)", ha="center", va="top", fontsize=6.4, fontweight="bold", color=PAL["ink"])

    ax.set_xticks(x)
    ax.set_xticklabels([lbl for _, lbl in order], rotation=28, ha="right", fontsize=6.5, family="monospace")
    ax.set_ylim(0, 6.2)
    ax.set_ylabel(r"Subsite $\mathrm{C}\alpha$ RMSF ($\mathrm{\AA}$)", fontsize=7.5)
    ax.set_title("Bipartite subsite dynamics: TESK2 vs TESK1", fontsize=8.0, fontweight="bold", pad=5)
    ax.legend(loc="upper left", ncol=2, frameon=False, fontsize=6.2, handlelength=1.2, columnspacing=1.0)
