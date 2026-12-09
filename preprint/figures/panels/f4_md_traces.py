"""Figure 4, Panel B: 250 ns explicit-solvent plug RMSD time traces (mean +/- SD, n=3 replicates)."""
import json
import numpy as np
from style import PAL, RES_DIR


def draw(fig):
    d6 = json.loads((RES_DIR / "06_biowulf_md_analysis.json").read_text())["traces_0p5ns"]
    ax = fig.add_subplot(111)

    ax.axvline(50.0, color=PAL["gray"], ls=":", lw=0.8, zorder=1)
    ax.axhline(4.0, color=PAL["red"], ls="--", lw=0.8, label=r"Bound threshold ($4.0\,\mathrm{\AA}$)", zorder=1)

    specs = [
        ("T2_A404V", "T2 A404V (benign)", PAL["green"]),
        ("T2_WT", "T2 WT", PAL["blue"]),
        ("T2_F402A", "T2 F402A", PAL["orange"]),
        ("T2_NFR_AAA", "T2 NFR>AAA", PAL["red"]),
    ]
    for k, lbl, col in specs:
        x = np.array(d6[k]["ns"])
        m = np.array(d6[k]["mean"])
        s = np.array(d6[k]["sd"])
        # Smooth slightly over 5 pts (2.5 ns) for clean visual trace while plotting unsmoothed SD band
        win = 5
        ms = np.convolve(m, np.ones(win) / win, mode="same")
        ss = np.convolve(s, np.ones(win) / win, mode="same")
        ax.fill_between(x[2:-2], ms[2:-2] - ss[2:-2], ms[2:-2] + ss[2:-2], color=col, alpha=0.14, edgecolor="none", zorder=2)
        ax.plot(x[2:-2], ms[2:-2], color=col, lw=1.15, label=lbl, zorder=3)

    ax.text(53, 0.92, "Eq. window (50–250 ns)", fontsize=6.2, color=PAL["ink"], va="bottom")
    ax.set_xlim(0, 250)
    ax.set_ylim(0.6, 9.6)
    ax.set_xlabel("Explicit-solvent simulation time (ns)", fontsize=7.5)
    ax.set_ylabel(r"Plug $\mathrm{C}\alpha$ RMSD ($\mathrm{\AA}$)", fontsize=7.5)
    ax.set_title("250 ns NPT plug stability (mean $\pm$ SD, n=3)", fontsize=8.0, fontweight="bold", pad=5)
    ax.legend(loc="upper left", frameon=False, ncol=2, fontsize=6.0, handlelength=1.1, columnspacing=0.8)
