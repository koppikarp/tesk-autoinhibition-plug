#!/usr/bin/env python3
"""
Generate 3 simple, high-impact 16:9 Twitter figures from verified results JSONs.
Matches the Okabe-Ito + Deep Red palette, pure white backgrounds, pure black typography,
Helvetica regular text, Menlo monospace sequences, and Computer Modern math symbols.
"""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle

REPO = Path(__file__).resolve().parents[2]
RES_DIR = REPO / "results"
DATA_DIR = REPO / "data"
OUT_DIR = REPO / "twitter"
OUT_DIR.mkdir(parents=True, exist_ok=True)

PAL = {
    "blue": "#0072B2",
    "blue_lt": "#EDF5FA",
    "green": "#009E73",
    "green_lt": "#E7F6F2",
    "orange": "#E69F00",
    "purple": "#CC79A7",
    "purple_lt": "#FBF5F8",
    "red": "#A50F15",
    "red_lt": "#F8ECEC",
    "gray": "#AEB8C0",
    "gray_lt": "#D6DDE3",
    "ink": "#000000",
    "white": "#FFFFFF",
}

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica", "Helvetica Neue", "Arial"],
    "font.monospace": ["Menlo", "Courier"],
    "mathtext.fontset": "cm",
    "text.color": "#000000",
    "axes.labelcolor": "#000000",
    "xtick.color": "#000000",
    "ytick.color": "#000000",
    "axes.edgecolor": "#000000",
    "figure.facecolor": "#FFFFFF",
    "axes.facecolor": "#FFFFFF",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.9,
})


def _despine(ax, left=True):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_visible(left)


def make_fig1():
    d3 = json.loads((RES_DIR / "03_structural_and_esmfold.json").read_text())
    esm = d3["esmfold_tests"]
    bsa1 = d3["bsa"]["TESK1"]["bsa_A2"]
    bsa2 = d3["bsa"]["TESK2"]["bsa_A2"]
    ncof = len(d3["cofilin_clashed_residues"])
    cmin = d3["cofilin_min_dist"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.0, 5.625), gridspec_kw={"width_ratios": [1.05, 1.0], "wspace": 0.34})
    fig.suptitle("A >550-Myr C-terminal plug blocks the Cofilin pocket in TESK1 & TESK2",
                 fontsize=13.5, fontweight="bold", y=0.96, color=PAL["ink"])

    # Panel A: Chordate domain architecture
    _despine(ax1, left=False)
    ax1.set_xlim(-10, 690)
    ax1.set_ylim(-0.65, 3.65)
    ax1.invert_yaxis()
    ax1.set_yticks([])
    tracks = [
        ("Human TESK1 (626 aa)", 626, [(53, 316, "Kinase", PAL["blue"]), (378, 396, "", PAL["red"]), (435, 441, "", PAL["green"]), (446, 626, "Pro-rich", PAL["blue_lt"])]),
        ("Human TESK2 (571 aa)", 571, [(49, 313, "Kinase", PAL["blue"]), (399, 417, "", PAL["red"]), (454, 460, "", PAL["green"]), (465, 571, "Pro-rich", PAL["blue_lt"])]),
        ("Lancelet TESK (>550 Myr)", 664, [(53, 317, "Kinase", PAL["blue"]), (428, 446, "", PAL["red"])]),
        ("Human LIMK1 (0/1,664 C-term)", 647, [(20, 140, "LIM1/2", PAL["purple_lt"]), (160, 250, "PDZ", PAL["purple_lt"]), (339, 604, "Kinase", PAL["purple"])]),
    ]
    for y, (lbl, L, blks) in enumerate(tracks):
        ax1.plot([1, L], [y, y], color=PAL["ink"], lw=1.4, zorder=1)
        ax1.text(0, y - 0.25, lbl, ha="left", va="bottom", fontsize=9.8, fontweight="bold", color=PAL["ink"])
        for s, e, nm, col in blks:
            w = max(18, e - s)
            ax1.add_patch(FancyBboxPatch((s, y - 0.15), w, 0.30, boxstyle="round,pad=0,rounding_size=0.04",
                                         facecolor=col, edgecolor=PAL["ink"], lw=0.9, zorder=3))
            if w >= 60 and nm:
                tcol = PAL["white"] if col in (PAL["blue"], PAL["purple"]) else PAL["ink"]
                ax1.text(s + w / 2, y, nm, ha="center", va="center", fontsize=8.8, fontweight="bold", color=tcol, zorder=4)

    ax1.annotate("19-aa Plug", xy=(387, -0.15), xytext=(387, -0.45), ha="center", va="bottom",
                 fontsize=9.2, fontweight="bold", color=PAL["red"], arrowprops=dict(arrowstyle="->", color=PAL["red"], lw=1.1))
    ax1.annotate("pSer437", xy=(438, 0.15), xytext=(510, 0.42), ha="center", fontsize=8.8, color=PAL["ink"],
                 arrowprops=dict(arrowstyle="->", color=PAL["green"], lw=1.0))
    ax1.annotate("pSer456", xy=(457, 1.15), xytext=(515, 1.42), ha="center", fontsize=8.8, color=PAL["ink"],
                 arrowprops=dict(arrowstyle="->", color=PAL["green"], lw=1.0))
    ax1.text(440, 2.28, "Plug before 14-3-3", ha="left", va="top", fontsize=8.8, style="italic", color=PAL["red"])
    ax1.set_xlabel("Amino acid position", fontsize=10.5)
    ax1.tick_params(labelsize=9.2)
    ax1.set_title("Chordate stem origin (>550 Myr)", fontsize=11.2, fontweight="bold", pad=10)

    # Panel B: Zero-MSA ESMFold docking + steric clash summary
    _despine(ax2, left=True)
    order = [
        ("Frog_TESK2", "Frog TESK2 WT"),
        ("Human_TESK2_40_435_WT", "Human TESK2 WT"),
        ("Human_TESK2_40_435_S403D", "TESK2 S403D"),
        ("Human_TESK2_40_435_NFR_AAA", "TESK2 NFR>AAA"),
        ("NegCtrl_LIMK1_natTESK2_plug", "LIMK1 + TESK2 plug"),
        ("Human_TESK1_45_420_WT", "Human TESK1 WT"),
    ]
    lbls, vals, cols = [], [], []
    for k, nm in order:
        if k in esm:
            v = esm[k]["plug_mean_ca_dist_vs_af"]
            lbls.append(nm)
            vals.append(v)
            cols.append(PAL["green"] if v < 8.5 else (PAL["red"] if ("NFR" in k or "LIMK1" in k) else PAL["gray"]))

    y = np.arange(len(lbls))
    ax2.barh(y, vals, 0.58, color=cols, edgecolor=PAL["ink"], lw=0.8)
    ax2.axvline(8.0, color=PAL["red"], ls="--", lw=1.1, label=r"Docked ($<8\,\mathrm{\AA}$)")
    for i, v in enumerate(vals):
        tx = max(v + 0.9, 8.7) if v < 8.4 else v + 0.9
        ax2.text(tx, y[i], f"{v:.1f} $\\mathrm{{\\AA}}$", va="center", ha="left", fontsize=9.2, fontweight="bold")
    ax2.set_yticks(y)
    ax2.set_yticklabels(lbls, fontsize=9.5, fontweight="bold")
    ax2.invert_yaxis()
    ax2.set_xlim(0, 48)
    ax2.set_xlabel(r"ESMFold plug $\mathrm{C}\alpha$ deviation ($\mathrm{\AA}$)", fontsize=10.5)
    ax2.tick_params(labelsize=9.2)
    ax2.set_title("Zero-MSA ESMFold + Cofilin clashes", fontsize=11.2, fontweight="bold", pad=10)
    ax2.legend(loc="upper right", frameon=False, fontsize=9.2)
    lo_b, hi_b = min(bsa1, bsa2), max(bsa1, bsa2)
    ax2.text(0.97, 0.22,
             f"Buried surface: {lo_b:.0f}–{hi_b:.0f} $\\mathrm{{\\AA}}^2$\n"
             f"Occludes {ncof} Cofilin res (min {cmin} $\\mathrm{{\\AA}}$)",
             transform=ax2.transAxes, ha="right", va="bottom", fontsize=9.0, color=PAL["ink"],
             bbox=dict(boxstyle="square,pad=0.45", fc=PAL["white"], ec=PAL["ink"], lw=0.85))

    fig.subplots_adjust(left=0.04, right=0.97, top=0.83, bottom=0.14)
    out = OUT_DIR / "tweet_fig1_evolution_and_clash.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    print(f"Wrote {out} ({out.stat().st_size / 1024:.1f} KB)")


def make_fig2():
    d6 = json.loads((RES_DIR / "06_biowulf_md_analysis.json").read_text())
    tr = d6["traces_0p5ns"]
    sum_md = d6["summary"]
    sub = d6["subsite_rmsf_summary"]
    w_p = d6["welch_tests"]["T2_WT_vs_NFR_AAA_bound_lt4A_p"]
    p_t2_t1 = d6["welch_tests"]["T2_WT_vs_T1_WT_plug_rmsd_p"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.0, 5.625), gridspec_kw={"width_ratios": [1.3, 1.0], "wspace": 0.28})
    fig.suptitle(r"4.5 $\mu$s explicit-solvent MD: TESK2 locks tight; TESK1 is dynamic",
                 fontsize=13.5, fontweight="bold", y=0.96, color=PAL["ink"])

    # Panel A: 250 ns RMSD traces
    _despine(ax1)
    ax1.axvline(50, color=PAL["gray"], ls=":", lw=1.1)
    ax1.axhline(4.0, color=PAL["red"], ls="--", lw=1.1, label=r"Bound threshold ($4.0\,\mathrm{\AA}$)")
    specs = [
        ("T2_A404V", f"TESK2 A404V benign ({sum_md['T2_A404V']['plug_bound_lt4A_pct_mean']:.1f}%)", PAL["green"]),
        ("T2_WT", f"TESK2 WT ({sum_md['T2_WT']['plug_bound_lt4A_pct_mean']:.1f}%)", PAL["blue"]),
        ("T2_F402A", f"TESK2 F402A ({sum_md['T2_F402A']['plug_bound_lt4A_pct_mean']:.1f}%)", PAL["orange"]),
        ("T2_NFR_AAA", f"TESK2 NFR>AAA ({sum_md['T2_NFR_AAA']['plug_bound_lt4A_pct_mean']:.1f}%)", PAL["red"]),
    ]
    for k, lbl, col in specs:
        x = np.array(tr[k]["ns"])
        m = np.array(tr[k]["mean"])
        s = np.array(tr[k]["sd"])
        win = 5
        ms = np.convolve(m, np.ones(win) / win, mode="same")
        ss = np.convolve(s, np.ones(win) / win, mode="same")
        ax1.fill_between(x[2:-2], ms[2:-2] - ss[2:-2], ms[2:-2] + ss[2:-2], color=col, alpha=0.14, edgecolor="none")
        ax1.plot(x[2:-2], ms[2:-2], color=col, lw=1.8, label=lbl)

    ax1.text(54, 0.92, "Eq. window (50–250 ns)", fontsize=8.8, color=PAL["ink"], va="bottom")
    ax1.set_xlim(0, 250)
    ax1.set_ylim(0.5, 9.8)
    ax1.set_xlabel("Simulation time (ns)", fontsize=10.5)
    ax1.set_ylabel(r"Plug $\mathrm{C}\alpha$ RMSD ($\mathrm{\AA}$)", fontsize=10.5)
    ax1.tick_params(labelsize=9.2)
    ax1.set_title(f"NFR>AAA vs WT occupancy: $p = {w_p:.1e}$", fontsize=11.0, fontweight="bold", pad=10)
    ax1.legend(loc="upper left", frameon=False, fontsize=8.3, handlelength=1.4)

    # Panel B: Bipartite subsite RMSF highlighting TESK2 GGKIKFFD vs TESK1 GGKIKLLD
    _despine(ax2)
    order = [
        ("T2_A404V", "T2\nA404V"),
        ("T2_WT", "T2\nWT"),
        ("T2_NFR_AAA", "T2\nNFR>AAA"),
        ("T1_WT", "T1\nWT"),
        ("T1_R384W", "T1\nR384W"),
    ]
    x = np.arange(len(order))
    w = 0.35
    v_m = [sub[k]["vnpfs_dl_mean"] for k, _ in order]
    v_s = [sub[k]["vnpfs_dl_sd"] for k, _ in order]
    k_m = [sub[k]["ggkik_d_mean"] for k, _ in order]
    k_s = [sub[k]["ggkik_d_sd"] for k, _ in order]

    ax2.bar(x - w / 2, v_m, w, yerr=v_s, capsize=3, color=PAL["orange"], edgecolor=PAL["ink"], lw=0.7,
            error_kw=dict(lw=0.9, ecolor=PAL["ink"]), label="N-half (VNPFS..DL)")
    ax2.bar(x + w / 2, k_m, w, yerr=k_s, capsize=3, color=PAL["blue"], edgecolor=PAL["ink"], lw=0.7,
            error_kw=dict(lw=0.9, ecolor=PAL["ink"]), label="C-half (GGKIK..D)")

    ax2.axvline(2.5, color=PAL["gray"], ls="--", lw=1.1)
    ax2.text(1.0, 5.45, "TESK2\nGGKIKFFD", ha="center", va="top", fontsize=9.2, fontweight="bold", color=PAL["ink"])
    ax2.text(3.5, 5.45, "TESK1\nGGKIKLLD", ha="center", va="top", fontsize=9.2, fontweight="bold", color=PAL["ink"])
    ax2.set_xticks(x)
    ax2.set_xticklabels([lbl for _, lbl in order], fontsize=8.8, fontweight="bold")
    ax2.set_ylim(0, 6.6)
    ax2.set_ylabel(r"Subsite $\mathrm{C}\alpha$ RMSF ($\mathrm{\AA}$)", fontsize=10.5)
    ax2.tick_params(labelsize=9.2)
    ax2.set_title(f"TESK1 C-half is mobile ($p = {p_t2_t1:.3f}$ vs T2)", fontsize=11.0, fontweight="bold", pad=10)
    ax2.legend(loc="upper left", ncol=2, frameon=False, fontsize=8.3, columnspacing=0.9)

    fig.subplots_adjust(left=0.07, right=0.97, top=0.83, bottom=0.14)
    out = OUT_DIR / "tweet_fig2_md_lock_and_split.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    print(f"Wrote {out} ({out.stat().st_size / 1024:.1f} KB)")


def make_fig3():
    d4 = json.loads((RES_DIR / "04_genetics_vep_cancer_gtex.json").read_text())
    gn = d4["gnomad"]
    vep = d4["vep"]
    c1 = json.loads((DATA_DIR / "cbio_TESK1.json").read_text())
    c2 = json.loads((DATA_DIR / "cbio_TESK2.json").read_text())

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.0, 5.625), gridspec_kw={"width_ratios": [1.0, 1.15], "wspace": 0.28})
    fig.suptitle("Human gnomAD v4 selection & TCGA tumors hitting the plug",
                 fontsize=13.5, fontweight="bold", y=0.96, color=PAL["ink"])

    # Panel A: gnomAD constraint bar chart
    _despine(ax1)
    bars = [
        ("T1\nCore", gn["TESK1"]["regions"]["Core"]["mean_ac"], PAL["blue"]),
        ("T1\nLinker", gn["TESK1"]["regions"]["Linker"]["mean_ac"], PAL["gray"]),
        ("T1\nPlug", gn["TESK1"]["regions"]["Plug"]["mean_ac"], PAL["red"]),
        ("T2\nCore", gn["TESK2"]["regions"]["Core"]["mean_ac"], PAL["blue"]),
        ("T2\nLinker", gn["TESK2"]["regions"]["Linker"]["mean_ac"], PAL["gray"]),
        ("T2\nPlug", gn["TESK2"]["regions"]["Plug"]["mean_ac"], PAL["red"]),
        ("L1\nTail", gn["LIMK1"]["regions"]["Tail"]["mean_ac"], PAL["purple_lt"]),
    ]
    x = np.arange(len(bars))
    vals = [b[1] for b in bars]
    cols = [b[2] for b in bars]
    ax1.bar(x, vals, width=0.62, color=cols, edgecolor=PAL["ink"], lw=0.8)
    for i, v in enumerate(vals):
        ax1.text(i, v + 1.3, f"{v:.1f}", ha="center", va="bottom",
                 fontsize=9.2, fontweight="bold" if "Plug" in bars[i][0] else "normal")
    ax1.set_xticks(x)
    ax1.set_xticklabels([b[0] for b in bars], fontsize=9.0, fontweight="bold")
    ax1.set_ylim(0, 58)
    ax1.set_ylabel("gnomAD v4 missense AC / residue", fontsize=10.5)
    ax1.tick_params(labelsize=9.2)
    ax1.set_title("Purifying selection inside the plug", fontsize=11.0, fontweight="bold", pad=10)
    p_t1 = gn["TESK1"]["regions"]["stats_vs_controls"]["mw_plug_vs_linker_p"]
    p_t2 = gn["TESK2"]["regions"]["stats_vs_controls"]["mw_plug_vs_linker_p"]
    ax1.text(0.04, 0.94,
             f"Plug vs Linker MW-U:\n  TESK1 $p = {p_t1:.1e}$ | TESK2 $p = {p_t2:.1e}$\n"
             f"VEP REVEL peak:\n  TESK1 $p = {vep['TESK1']['p_revel']:.1e}$ | TESK2 $p = {vep['TESK2']['p_revel']:.1e}$",
             transform=ax1.transAxes, va="top", ha="left", fontsize=8.4, color=PAL["ink"],
             bbox=dict(boxstyle="square,pad=0.4", fc=PAL["white"], ec=PAL["ink"], lw=0.8))

    # Panel B: TCGA lollipop focusing cleanly on plug missense + plug-chopping truncations
    _despine(ax2, left=False)
    ax2.set_xlim(1, 645)
    ax2.set_ylim(-0.35, 2.75)
    ax2.set_yticks([])

    t1_off = {(368, True): (125, 2.15), (369, True): (125, 2.15), (370, True): (125, 2.15),
              (377, True): (275, 2.45), (384, False): (405, 2.45), (387, False): (490, 2.15), (388, False): (515, 1.88)}
    t2_off = {(353, True): (130, 0.94), (405, False): (315, 1.12), (411, False): (450, 1.15),
              (411, True): (510, 0.86), (412, True): (510, 0.86), (436, True): (525, 0.62)}

    for yb, title, raw, prng, krng, s14, L, offs in [
        (1.48, f"TESK1 (TCGA n={len(c1)})", c1, (378, 396), (53, 316), 437, 626, t1_off),
        (0.18, f"TESK2 (TCGA n={len(c2)})", c2, (399, 417), (49, 313), 456, 571, t2_off),
    ]:
        ax2.add_patch(Rectangle((krng[0], yb - 0.06), krng[1] - krng[0], 0.12, fc=PAL["blue_lt"], ec=PAL["ink"], lw=0.7, zorder=2))
        ax2.add_patch(Rectangle((prng[0], yb - 0.075), prng[1] - prng[0], 0.15, fc=PAL["red"], ec=PAL["ink"], lw=0.8, zorder=3))
        ax2.plot([1, L], [yb, yb], color=PAL["ink"], lw=1.3, zorder=1)
        ax2.text(4, yb - 0.14, title, va="top", ha="left", fontsize=9.6, fontweight="bold", color=PAL["ink"])

        counts = {}
        for m in raw:
            pos = m.get("proteinPosStart")
            if not pos or pos < 0:
                continue
            is_tr = m.get("mutationType") in ("Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins")
            in_p = prng[0] <= pos <= prng[1]
            counts[(pos, is_tr, in_p)] = counts.get((pos, is_tr, in_p), []) + [m.get("proteinChange", "")]

        for (pos, is_tr, in_p), chgs in counts.items():
            h = 0.16 + 0.08 * min(3, len(chgs))
            hit = in_p or (is_tr and krng[1] <= pos <= s14)
            col = PAL["red"] if hit else PAL["gray"]
            ax2.plot([pos, pos], [yb + 0.06, yb + 0.06 + h], color=col, lw=1.3 if hit else 0.7, zorder=3 if hit else 2)
            ax2.scatter([pos], [yb + 0.06 + h], color=col, marker="^" if is_tr else "o",
                        s=38 if hit else 12, zorder=4 if hit else 2)
            if hit:
                lbl = "/".join(sorted(set(chgs)))
                xy_t = offs.get((pos, is_tr), (pos + 20, yb + 0.45))
                ax2.annotate(lbl, xy=(pos, yb + 0.06 + h), xytext=xy_t,
                             fontsize=8.0, family="monospace", fontweight="bold", color=PAL["ink"],
                             arrowprops=dict(arrowstyle="->", color=PAL["red"], lw=0.9))

    ax2.set_xlabel("Residue position", fontsize=10.5)
    ax2.tick_params(labelsize=9.2)
    ax2.set_title("Somatic plug hits & plug-deleting truncations", fontsize=11.0, fontweight="bold", pad=10)

    fig.subplots_adjust(left=0.07, right=0.98, top=0.83, bottom=0.14)
    out = OUT_DIR / "tweet_fig3_genetics_cancer.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    print(f"Wrote {out} ({out.stat().st_size / 1024:.1f} KB)")


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
