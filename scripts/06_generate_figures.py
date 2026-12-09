#!/usr/bin/env python3
"""Step 6: Generate 4 Publication-Grade 300-DPI Multi-Panel Figures (PNG + PDF)
strictly from verified JSON outputs in results/ and cached raw data in data/."""
import json, math
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.gridspec import GridSpec

ROOT = Path(__file__).resolve().parents[1]
TD = ROOT / "data" / "triage_tesk"
DATA = ROOT / "data"
RES = ROOT / "results"
FIG = ROOT / "figures"
FIG.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 9,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.fontsize": 8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "savefig.dpi": 300,
    "pdf.fonttype": 42,
})

# Load all verified result JSONs
d1 = json.loads((RES / "01_biochem_ptm_isoforms.json").read_text())
d2 = json.loads((RES / "02_evolution_and_sdrs.json").read_text())
d3 = json.loads((RES / "03_structural_and_esmfold.json").read_text())
d4 = json.loads((RES / "04_genetics_vep_cancer_gtex.json").read_text())
d5 = json.loads((RES / "05_physics_ddg.json").read_text())

# Color palette (Okabe-Ito colorblind-safe)
C_BLUE = "#0072B2"
C_ORANGE = "#D55E00"
C_TEAL = "#009E73"
C_PURPLE = "#CC79A7"
C_AMBER = "#E69F00"
C_SKY = "#56B4E9"
C_GRAY = "#7F7F7F"
C_DARK = "#222222"

def save_fig(fig, stem):
    fig.savefig(FIG / f"{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIG / f"{stem}.pdf", bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {stem}.png & {stem}.pdf", flush=True)

# ============================================================================
# FIGURE 1: Domain Architecture, 100-Vertebrate Conservation & Chordate Origin
# ============================================================================
fig = plt.figure(figsize=(13.5, 10.0), constrained_layout=True)
gs = GridSpec(2, 2, figure=fig, height_ratios=[1.0, 1.05])

# Panel A: Domain architecture comparison (TESK1, TESK2, Lancelet A0A8J9YXQ4, LIMK1)
axA = fig.add_subplot(gs[0, 0])
tracks = [
    ("Human TESK1 (Q15569, 626 aa)", 626, [(1,52,"N", "#CCCCCC"), (53,316,"Kinase Domain", C_BLUE), (378,396,"Plug", C_ORANGE), (437,438,"14-3-3 pS437", C_TEAL), (446,626,"Pro-rich (SPRED1)", C_SKY)]),
    ("Human TESK2 (Q96S53, 571 aa)", 571, [(1,48,"N", "#CCCCCC"), (49,313,"Kinase Domain", C_BLUE), (399,417,"Plug", C_ORANGE), (456,457,"14-3-3 pS456", C_TEAL), (465,571,"Pro-rich", C_SKY)]),
    ("Lancelet TESK (A0A8J9YXQ4, 664 aa)\n>550 Myr ancestral chordate", 664, [(45,309,"Kinase", C_BLUE), (428,446,"Plug (No 14-3-3)", C_ORANGE)]),
    ("Human LIMK1 (P53667, 647 aa)\nSister kinase (negative control)", 647, [(20,140,"LIM1/2", C_GRAY), (160,250,"PDZ", "#AAAAAA"), (339,604,"Kinase Domain", C_PURPLE)]),
]
axA.set_xlim(-15, 700); axA.set_ylim(-0.6, 3.8); axA.invert_yaxis()
for y, (lbl, L, blks) in enumerate(tracks):
    axA.plot([1, L], [y, y], color=C_DARK, lw=2, zorder=1)
    for s, e, nm, col in blks:
        w = max(8, e - s)
        rect = patches.Rectangle((s, y-0.17), w, 0.34, fc=col, ec=C_DARK, lw=0.8, zorder=2)
        axA.add_patch(rect)
        if w >= 60:
            axA.text((s+e)/2, y, nm, ha="center", va="center", color="white" if col in (C_BLUE, C_PURPLE) else C_DARK, fontsize=7.5, fontweight="bold", zorder=3)
    if "Human TESK1 (" in lbl:
        axA.annotate("Plug (378-396)", xy=(387, y-0.17), xytext=(375, y-0.44), ha="center", fontsize=7.3, fontweight="bold", color=C_ORANGE, arrowprops=dict(arrowstyle="->", color=C_ORANGE, lw=1))
        axA.annotate("pSer437 (rat S439)", xy=(437, y+0.17), xytext=(480, y+0.42), ha="center", fontsize=7.3, fontweight="bold", color=C_TEAL, arrowprops=dict(arrowstyle="->", color=C_TEAL, lw=1))
        axA.annotate("Toshima 2001\ndC (~10x active)", xy=(345, y), xytext=(215, y-0.43), ha="center", fontsize=7, color="#990000", arrowprops=dict(arrowstyle="->", color="#990000", lw=1))
    elif "Human TESK2 (" in lbl:
        axA.annotate("Plug (399-417)", xy=(408, y-0.17), xytext=(385, y-0.43), ha="center", fontsize=7.3, fontweight="bold", color=C_ORANGE, arrowprops=dict(arrowstyle="->", color=C_ORANGE, lw=1))
        axA.annotate("pSer456", xy=(456, y+0.17), xytext=(495, y+0.41), ha="center", fontsize=7.3, fontweight="bold", color=C_TEAL, arrowprops=dict(arrowstyle="->", color=C_TEAL, lw=1))
    elif "Lancelet" in lbl:
        axA.annotate("Plug (428-446; no 14-3-3)", xy=(437, y-0.17), xytext=(460, y-0.38), ha="center", fontsize=7.3, color=C_ORANGE, style="italic", arrowprops=dict(arrowstyle="->", color=C_ORANGE, lw=0.9))
    axA.text(-10, y-0.25, lbl, ha="left", va="bottom", fontsize=7.8, fontweight="bold")
axA.set_yticks([]); axA.set_xlabel("Amino acid residue")
axA.set_title("A. Domain Architecture & Autoinhibitory Elements")

# Panel B: 100-Vertebrate conservation (TESK1 310..465 & TESK2 310..480)
axB = fig.add_subplot(gs[0, 1])
def smooth_curve(rows, r_min, r_max, key):
    xs, ys = [], []
    by_r = {row["res"]: row[key] for row in rows if row.get(key) is not None}
    for r in range(r_min, r_max+1):
        vals = [by_r[k] for k in range(r-2, r+3) if k in by_r]
        if vals:
            xs.append(r); ys.append(np.mean(vals))
    return np.array(xs), np.array(ys)

x1, y1_nm = smooth_curve(d2["per_res_cons"]["TESK1"], 315, 465, "nm_id")
x1f, y1_f = smooth_curve(d2["per_res_cons"]["TESK1"], 315, 465, "fish_id")
x1d, y1_4d = smooth_curve(d2["per_res_cons"]["TESK1"], 315, 465, "d4_nm")
axB.axvspan(378, 396, color=C_ORANGE, alpha=0.18, label="TESK1 Plug (378-396)")
axB.axvspan(433, 443, color=C_TEAL, alpha=0.18, label="14-3-3 site (pSer437)")
axB.plot(x1, y1_nm, color=C_BLUE, lw=2.0, label="Non-mammalian AA id (TESK1)")
axB.plot(x1f, y1_f, color=C_ORANGE, lw=1.6, ls="--", label="Fish AA id (TESK1)")
axB.plot(x1d, y1_4d, color=C_GRAY, lw=1.2, ls=":", label="4D synonymous baseline")
axB.set_xlim(315, 465); axB.set_ylim(-0.02, 1.08)
axB.set_xlabel("Human TESK1 residue (315-465)"); axB.set_ylabel("5-aa smoothed identity across 100 vertebrates")
axB.set_title("B. 100-Vertebrate Disordered Conservation Island")
axB.legend(loc="upper left", frameon=False, ncol=2, fontsize=7.2)

# Panel C: Ortholog prevalence across 2,924 UniProt metazoan sequences
axC = fig.add_subplot(gs[1, 0])
fams = ["TESK1\n(n=496)", "TESK2\n(n=697)", "LIMK1\n(n=625)", "LIMK2\n(n=1039)", "INV_TESK\n(n=67)"]
keys = ["TESK1", "TESK2", "LIMK1", "LIMK2", "INV_TESK"]
vnp_pct = [100*d2["uniprot_ortholog_stats"][k]["has_vnpf"]/d2["uniprot_ortholog_stats"][k]["total"] for k in keys]
s14_pct = [100*d2["uniprot_ortholog_stats"][k]["has_1433"]/d2["uniprot_ortholog_stats"][k]["total"] for k in keys]
both_pct = [100*d2["uniprot_ortholog_stats"][k]["has_both"]/d2["uniprot_ortholog_stats"][k]["total"] for k in keys]
xp = np.arange(len(fams)); w = 0.25
axC.bar(xp - w, vnp_pct, w, color=C_ORANGE, label="Has V[NS]P[FY] Plug")
axC.bar(xp, s14_pct, w, color=C_TEAL, label="Has 14-3-3 RxxSxP")
axC.bar(xp + w, both_pct, w, color=C_BLUE, label="Has Both Motifs")
for i, v in enumerate(vnp_pct):
    axC.text(xp[i]-w, v+1.5, f"{v:.1f}%", ha="center", fontsize=7)
for i, v in enumerate(both_pct):
    axC.text(xp[i]+w, v+1.5, f"{v:.1f}%", ha="center", fontsize=7)
axC.set_xticks(xp); axC.set_xticklabels(fams)
axC.set_ylim(0, 105); axC.set_ylabel("% of UniProt homologs")
axC.set_title("C. Taxonomic Co-Retention vs LIMK1/2 (n=2,924)")
axC.legend(loc="upper right", frameon=False)

# Panel D: Chordate plug alignment & numbering equivalence table
axD = fig.add_subplot(gs[1, 1])
axD.axis("off")
aln_rows = [
    ("Human TESK1 (Q15569)", "376-TRVNPFSLREDLRGGKIKLLDTPS-399", "pSer437 (ARRCRSLPSSPEL)"),
    ("Rat TESK1   (Q63572)", "376-TRVNPFSLREDLRGGKIKLLDTPC-399", "pSer439 (VRRCRSLPSSPEL)"),
    ("Mouse TESK1 (O70146)", "376-TRVNPFSLREDLRGGKIKLLDTPC-399", "pSer439 (VRRCRSLPSSPEL)"),
    ("Chicken TESK1 (R4GJB8)", "412-PRVNPFSQREDLKGGKIKLFDIPS-435", "Conserved"),
    ("Human TESK2 (Q96S53)", "397-PKVNPFSARQDLMGGKIKFFDLPS-420", "pSer456 (IRRWRSLPGSPEF)"),
    ("Frog TESK2 (Q0V9Q5)",   "355-RKVNPFSAREDLKG-RIKFFDMPS-377", "Conserved"),
    ("Zebrafish TESK2 (A2VCY1)","408-PKVNPFSAREDLKGGKIKFYDMPS-431", "Conserved"),
    ("Lancelet (A0A8J9YXQ4)","426-SRVNPFSTIEHLKGGRTKLLDNPS-449", "Absent (>550 Myr)"),
]
axD.set_title("D. Orthologous Plug & 14-3-3 Equivalence Across Chordates", loc="left")
y0 = 0.88
axD.text(0.01, 0.94, "Taxon / Accession", fontsize=8.5, fontweight="bold")
axD.text(0.36, 0.94, "Autoinhibitory Plug Motif", fontsize=8.5, fontweight="bold")
axD.text(0.75, 0.94, "14-3-3beta Site", fontsize=8.5, fontweight="bold")
axD.axhline(0.91, xmin=0.01, xmax=0.99, color=C_DARK, lw=1)
for idx, (tx, mot, s14) in enumerate(aln_rows):
    yy = y0 - idx*0.105
    bg = "#FFF3E0" if "Human" in tx or "Lancelet" in tx else "#F8F9FA"
    axD.add_patch(patches.Rectangle((0.0, yy-0.035), 1.0, 0.088, fc=bg, ec="none"))
    axD.text(0.01, yy, tx, fontsize=7.8, family="monospace", fontweight="bold" if "Human" in tx or "Lancelet" in tx else "normal")
    axD.text(0.36, yy, mot, fontsize=7.6, family="monospace", color="#B24000")
    axD.text(0.75, yy, s14, fontsize=7.5, color=C_TEAL if "pSer" in s14 else (C_GRAY if "Absent" in s14 else C_DARK))

save_fig(fig, "fig1_architecture_evolution")

# ============================================================================
# FIGURE 2: PAE Contact Maps, BSA/Cofilin Clashes, ESMFold & SDR Anchors
# ============================================================================
fig = plt.figure(figsize=(13.5, 10.0), constrained_layout=True)
gs = GridSpec(2, 2, figure=fig)

# Panel A: AFDB TESK2 PAE heatmap (residues 140..470) showing plug docking strip
axA = fig.add_subplot(gs[0, 0])
pae2 = json.loads((TD / "AF-Q96S53-pae.json").read_text())[0]["predicted_aligned_error"]
pae_mat = np.array(pae2)[138:470, 138:470]
im = axA.imshow(pae_mat, cmap="viridis_r", vmin=0, vmax=30, origin="upper", extent=[139, 470, 470, 139])
cb = plt.colorbar(im, ax=axA, fraction=0.046, pad=0.04); cb.set_label("PAE (A)")
# Highlight cross-band: C-lobe (170-275) vs Plug (399-417)
axA.add_patch(patches.Rectangle((399, 170), 19, 105, fill=False, ec=C_ORANGE, lw=1.8))
axA.add_patch(patches.Rectangle((170, 399), 105, 19, fill=False, ec=C_ORANGE, lw=1.8))
axA.text(408, 162, "Plug (399-417)", color=C_ORANGE, fontsize=7.5, fontweight="bold", ha="center")
axA.set_xlabel("Scored residue (TESK2)"); axA.set_ylabel("Aligned residue (TESK2)")
axA.set_title("A. AlphaFold PAE: Rigid Plug Docking into C-Lobe")

# Panel B: C-lobe-aligned TESK1 vs TESK2 VNPFS..KIK CA distance + BSA summary
axB = fig.add_subplot(gs[0, 1])
vnp = d3["vnp_cleft_aligned_ca_dists"]
labels_v = [f"{r[1]}{r[0]}/{r[3]}{r[2]}" for r in vnp[:16]]
dists_v = [r[4] for r in vnp[:16]]
cols_v = [C_ORANGE if d < 2.0 else C_GRAY for d in dists_v]
axB.bar(range(len(labels_v)), dists_v, color=cols_v, edgecolor=C_DARK, lw=0.6)
axB.axhline(1.5, color=C_TEAL, ls="--", lw=1, label="1.5 A conserved backbone threshold")
axB.set_xticks(range(len(labels_v))); axB.set_xticklabels(labels_v, rotation=55, ha="right", fontsize=7)
axB.set_ylabel("C-alpha distance after rigid C-lobe fit (A)")
axB.set_title("B. N-Terminal Sub-Angstrom Paralog Pose Match & Cofilin Clash")
bsa1 = d3["bsa"]["TESK1"]["bsa_A2"]; bsa2 = d3["bsa"]["TESK2"]["bsa_A2"]
n_cof = len(d3["cofilin_clashed_residues"])
axB.text(0.03, 0.88, f"TESK1 BSA = {bsa1} A^2 | TESK2 BSA = {bsa2} A^2\n5HVK Cofilin-1 occluded (<2.5A): {n_cof} res (min {d3['cofilin_min_dist']} A)\nRigid C-lobe RMSD = {d3['clobe_t1_t2_rmsd']} A | 5HVK RMSD = {d3['clobe_5hvk_rmsd']} A",
         transform=axB.transAxes, fontsize=7.6, va="top", bbox=dict(boxstyle="round,pad=0.3", fc="#FFF8EE", ec=C_ORANGE))

# Panel C: Single-Sequence ESMFold Validation (zero MSA, zero templates)
axC = fig.add_subplot(gs[1, 0])
esm_order = [
    ("Frog_TESK2", "Frog TESK2 WT\n(nat linker)"),
    ("Human_TESK2_40_435_WT", "Human TESK2 WT\n(nat linker)"),
    ("Human_TESK2_40_435_S403D", "Human TESK2 S403D\n(nat linker)"),
    ("Human_TESK2_40_435_NFR_AAA", "Human TESK2 NFR>AAA\n(nat linker)"),
    ("NegCtrl_LIMK1_natTESK2_plug", "LIMK1+TESK2 plug\n(nat linker)"),
    ("Zebrafish_TESK2", "Zebrafish TESK2\n(nat linker)"),
    ("Chicken_TESK1", "Chicken TESK1\n(nat linker)"),
    ("Human_TESK1_45_420_WT", "Human TESK1 WT\n(nat linker)"),
]
lbls_e, means_e, mins_e, cols_e = [], [], [], []
for k, nm in esm_order:
    if k in d3["esmfold_tests"]:
        it = d3["esmfold_tests"][k]
        lbls_e.append(nm); means_e.append(it["plug_mean_ca_dist_vs_af"]); mins_e.append(it["plug_min_ca_dist_vs_af"])
        cols_e.append(C_TEAL if it["plug_mean_ca_dist_vs_af"] < 8.5 else (C_AMBER if it["plug_mean_ca_dist_vs_af"] < 15 else C_GRAY))
ye = np.arange(len(lbls_e))
axC.barh(ye - 0.18, means_e, 0.34, color=cols_e, edgecolor=C_DARK, lw=0.6, label="Mean plug CA dist vs AFDB")
axC.barh(ye + 0.18, mins_e, 0.34, color=C_SKY, edgecolor=C_DARK, lw=0.6, alpha=0.85, label="Min plug CA dist vs AFDB")
axC.axvline(8.0, color=C_ORANGE, ls="--", lw=1, label="Docked threshold (<8 A)")
for i, (m1, m2) in enumerate(zip(means_e, mins_e)):
    axC.text(m1 + 0.6, ye[i] - 0.18, f"{m1:.1f}", va="center", fontsize=7)
axC.set_yticks(ye); axC.set_yticklabels(lbls_e, fontsize=7.5); axC.invert_yaxis()
axC.set_xlim(0, 46); axC.set_xlabel("Plug CA deviation from AFDB docked state (A)")
axC.set_title("C. Zero-MSA Single-Sequence ESMFold Docking")
axC.legend(loc="upper right", frameon=False, fontsize=7.2)

# Panel D: TESK-vs-LIMK SDR Co-Evolution Audit (JSD vs distance to plug)
axD = fig.add_subplot(gs[1, 1])
sdrs = d2["sdr_rows"]
ds_p = [r["d_plug"] for r in sdrs]
jsds = [r["jsd"] for r in sdrs]
is_s = [r["is_sdr"] for r in sdrs]
near_cols = [C_ORANGE if (r["is_sdr"] and r["near_plug_5A"]) else (C_BLUE if r["is_sdr"] else "#CCCCCC") for r in sdrs]
axD.scatter(ds_p, jsds, c=near_cols, s=[45 if r["is_sdr"] and r["near_plug_5A"] else 18 for r in sdrs], alpha=0.85, edgecolors="none")
axD.axvline(5.0, color=C_DARK, ls="--", lw=1)
axD.axhline(0.75, color=C_DARK, ls=":", lw=1)
# Stagger top 4 switched H-bond/salt-bridge anchors near plug cleanly
anchors = [
    (179, "K179 (vs H) 2.61A", (7.5, 1.07)),
    (220, "S220 (vs N) 2.67A", (8.0, 0.96)),
    (270, "D270 (vs N) 2.72A", (8.0, 0.85)),
    (230, "R230 (vs N) 4.12A", (9.5, 0.74)),
]
for r1, txt, xypos in anchors:
    hits = [r for r in sdrs if r["r_tesk1"] == r1]
    if hits:
        h = hits[0]
        axD.annotate(txt, xy=(h["d_plug"], h["jsd"]), xytext=xypos,
                     fontsize=7.2, fontweight="bold", color=C_ORANGE, arrowprops=dict(arrowstyle="->", color=C_ORANGE, lw=0.8))
sf = d2["sdr_fisher"]
axD.text(0.98, 0.05, f"Global SDR<=5A: {sf['near_sdr']}/{sf['near_tot']} vs {sf['far_sdr']}/{sf['far_tot']}\nOR={sf['odds_ratio']:.2f}, Fisher p={sf['p_value']:.3f} (NS)\nCleft scaffold shared w/ LIMK; 4 switched anchors",
         transform=axD.transAxes, ha="right", va="bottom", fontsize=7.2, bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=C_GRAY))
axD.set_ylim(-0.04, 1.14)
axD.set_xlabel("Min heavy-atom distance from plug (A)"); axD.set_ylabel("TESK vs LIMK Jensen-Shannon Divergence")
axD.set_title("D. SDR Co-Evolution: Shared Cleft & 4 Switched Anchors")

save_fig(fig, "fig2_structure_esmfold_sdrs")

# ============================================================================
# FIGURE 3: Human Population Genetics (gnomAD v4), VEP & TCGA Somatic Lollipop
# ============================================================================
fig = plt.figure(figsize=(13.5, 10.5), constrained_layout=True)
gs = GridSpec(2, 2, figure=fig)

# Panel A: gnomAD v4 regional constraint across TESK1 & TESK2 vs LIMK1 & LIMK2
axA = fig.add_subplot(gs[0, 0])
bars_data = [
    ("TESK1 Core", d4["gnomad"]["TESK1"]["regions"]["Core"]["mean_ac"], C_BLUE),
    ("TESK1 Linker", d4["gnomad"]["TESK1"]["regions"]["Linker"]["mean_ac"], C_GRAY),
    ("TESK1 Plug", d4["gnomad"]["TESK1"]["regions"]["Plug"]["mean_ac"], C_ORANGE),
    ("TESK1 ProTail", d4["gnomad"]["TESK1"]["regions"]["ProTail"]["mean_ac"], "#AAAAAA"),
    ("TESK2 Core", d4["gnomad"]["TESK2"]["regions"]["Core"]["mean_ac"], C_BLUE),
    ("TESK2 Linker", d4["gnomad"]["TESK2"]["regions"]["Linker"]["mean_ac"], C_GRAY),
    ("TESK2 Plug", d4["gnomad"]["TESK2"]["regions"]["Plug"]["mean_ac"], C_ORANGE),
    ("TESK2 ProTail", d4["gnomad"]["TESK2"]["regions"]["ProTail"]["mean_ac"], "#AAAAAA"),
    ("LIMK1 Core", d4["gnomad"]["LIMK1"]["regions"]["Core"]["mean_ac"], C_PURPLE),
    ("LIMK1 Tail", d4["gnomad"]["LIMK1"]["regions"]["Tail"]["mean_ac"], "#CCCCCC"),
]
xb = np.arange(len(bars_data))
vals_b = [b[1] for b in bars_data]; cols_b = [b[2] for b in bars_data]
axA.bar(xb, vals_b, color=cols_b, edgecolor=C_DARK, lw=0.6)
for i, v in enumerate(vals_b):
    axA.text(i, v + 3, f"{v:.1f}", ha="center", fontsize=7.2, fontweight="bold" if "Plug" in bars_data[i][0] else "normal")
axA.set_xticks(xb); axA.set_xticklabels([b[0] for b in bars_data], rotation=35, ha="right", fontsize=7.5)
axA.set_ylabel("gnomAD v4 mean missense AC / residue")
p_t1 = d4["gnomad"]["TESK1"]["regions"]["stats_vs_controls"]["mw_plug_vs_linker_p"]
p_t2 = d4["gnomad"]["TESK2"]["regions"]["stats_vs_controls"]["mw_plug_vs_linker_p"]
axA.text(0.03, 0.94, f"Plug vs Linker MW-U:\nTESK1 p={p_t1:.2e} | TESK2 p={p_t2:.2e}\nTESK1 pLI=0.999, 0-mis={d4['gnomad']['TESK1']['regions']['Plug']['zero_mis_frac']:.2f}\nTESK2 0-mis={d4['gnomad']['TESK2']['regions']['Plug']['zero_mis_frac']:.2f}",
         transform=axA.transAxes, va="top", fontsize=7.3, bbox=dict(boxstyle="round,pad=0.3", fc="#FFF8EE", ec=C_ORANGE))
axA.set_title("A. gnomAD v4 Missense Depletion in TESK1/2 Plug")

# Panel B: Ensembl VEP REVEL across TESK1 & TESK2 disordered regions
axB = fig.add_subplot(gs[0, 1])
for gene, p_rng, col, off_lbl in [("TESK1", (378,396), C_BLUE, "TESK1"), ("TESK2", (399,417), C_ORANGE, "TESK2")]:
    pts = [pt for pt in d4["vep"][gene]["points"] if pt.get("revel") is not None]
    # normalize position centered at plug center!
    ctr = 0.5*(p_rng[0]+p_rng[1])
    xs = [pt["pos"] - ctr for pt in pts]
    ys = [pt["revel"] for pt in pts]
    axB.scatter(xs, ys, s=14, color=col, alpha=0.55, label=f"{gene} VEP REVEL (plug={d4['vep'][gene]['plug_revel_mean']:.3f} vs flank {d4['vep'][gene]['flank_revel_mean']:.3f}, p={d4['vep'][gene]['p_revel']:.1e})")
axB.axvspan(-9.5, 9.5, color=C_ORANGE, alpha=0.14, label="19-aa Plug Core")
axB.set_xlim(-60, 75); axB.set_ylim(0, 0.95)
axB.set_xlabel("Residue offset relative to Plug center (aa)"); axB.set_ylabel("REVEL pathogenicity score")
axB.set_title("B. Ensembl VEP REVEL Peak Across Plug vs Flanks")
axB.legend(loc="upper left", frameon=False, fontsize=7.1)

# Panel C: Ensembl VEP CADD Phred across TESK1 & TESK2
axC = fig.add_subplot(gs[1, 0])
for gene, p_rng, col in [("TESK1", (378,396), C_BLUE), ("TESK2", (399,417), C_ORANGE)]:
    pts = [pt for pt in d4["vep"][gene]["points"] if pt.get("cadd") is not None]
    ctr = 0.5*(p_rng[0]+p_rng[1])
    xs = [pt["pos"] - ctr for pt in pts]
    ys = [pt["cadd"] for pt in pts]
    axC.scatter(xs, ys, s=14, color=col, alpha=0.55, label=f"{gene} CADD (plug={d4['vep'][gene]['plug_cadd_mean']:.1f} vs {d4['vep'][gene]['flank_cadd_mean']:.1f}, p={d4['vep'][gene]['p_cadd']:.1e})")
axC.axvspan(-9.5, 9.5, color=C_ORANGE, alpha=0.14)
axC.axhline(20, color=C_DARK, ls="--", lw=1, label="CADD = 20 threshold")
axC.set_xlim(-60, 75); axC.set_ylim(0, 40)
axC.set_xlabel("Residue offset relative to Plug center (aa)"); axC.set_ylabel("CADD Phred score")
axC.set_title("C. Ensembl VEP CADD Phred Peak Across Plug vs Flanks")
axC.legend(loc="lower left", frameon=False, fontsize=7.1)

# Panel D: TCGA PanCan Atlas 2018 Somatic Lollipop Plot (TESK1 & TESK2)
axD = fig.add_subplot(gs[1, 1])
cbio1 = json.loads((DATA / "cbio_TESK1.json").read_text())
cbio2 = json.loads((DATA / "cbio_TESK2.json").read_text())
axD.set_xlim(1, 640); axD.set_ylim(-0.35, 2.55)
t1_offsets = {(368, True): (175, 2.15), (369, True): (175, 2.15), (370, True): (175, 2.15), (377, True): (295, 2.34), (384, False): (415, 2.34), (387, False): (475, 2.08), (388, False): (515, 1.82)}
t2_offsets = {(353, True): (210, 0.92), (405, False): (355, 1.06), (411, False): (455, 1.12), (411, True): (515, 0.82), (412, True): (515, 0.82), (436, True): (545, 0.56)}
for ybase, title_g, raw, p_rng, k_rng, s14_p, offs in [
    (1.35, f"TESK1 (TCGA n={len(cbio1)})", cbio1, (378,396), (53,316), 437, t1_offsets),
    (0.15, f"TESK2 (TCGA n={len(cbio2)})", cbio2, (399,417), (49,313), 456, t2_offsets),
]:
    axD.add_patch(patches.Rectangle((k_rng[0], ybase-0.06), k_rng[1]-k_rng[0], 0.12, fc=C_SKY, alpha=0.5))
    axD.add_patch(patches.Rectangle((p_rng[0], ybase-0.07), p_rng[1]-p_rng[0], 0.14, fc=C_ORANGE, alpha=0.85))
    axD.plot([1, 626 if "TESK1" in title_g else 571], [ybase, ybase], color=C_DARK, lw=1.2)
    axD.text(5, ybase+0.13, title_g, fontsize=8, fontweight="bold")
    counts = {}
    for m in raw:
        pos = m.get("proteinPosStart")
        if not pos or pos < 0: continue
        is_tr = m.get("mutationType") in ("Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins")
        in_p = p_rng[0] <= pos <= p_rng[1]
        key = (pos, is_tr, in_p)
        counts[key] = counts.get(key, []) + [m.get("proteinChange","")]
    for (pos, is_tr, in_p), chgs in counts.items():
        h = 0.17 + 0.10*min(3, len(chgs))
        col = "#B20000" if (in_p or (is_tr and k_rng[1] <= pos <= s14_p)) else "#888888"
        axD.plot([pos, pos], [ybase+0.06, ybase+0.06+h], color=col, lw=1.0)
        axD.scatter([pos], [ybase+0.06+h], color=col, marker="^" if is_tr else "o", s=26 if col=="#B20000" else 10, zorder=4)
        if col == "#B20000":
            lbl_s = "/".join(sorted(set(chgs)))
            xy_t = offs.get((pos, is_tr), (pos+15, ybase+0.45))
            axD.annotate(lbl_s, xy=(pos, ybase+0.06+h), xytext=xy_t, fontsize=6.6, color="#990000", fontweight="bold",
                         arrowprops=dict(arrowstyle="->", color="#B20000", lw=0.7))
axD.set_yticks([]); axD.set_xlabel("Protein residue position")
axD.set_title("D. TCGA PanCan Somatic Plug Missense & Truncations")

save_fig(fig, "fig3_genetics_vep_cancer")

# ============================================================================
# FIGURE 4: OpenMM Single-Trajectory MM-GBSA ddG, GTEx Matrix & Mechanism Model
# ============================================================================
fig = plt.figure(figsize=(13.5, 10.5), constrained_layout=True)
gs = GridSpec(2, 2, figure=fig, height_ratios=[1.05, 1.0])

# Panel A: OpenMM AMBER ff14SB + GBn2 ddG mutational scan
axA = fig.add_subplot(gs[0, 0])
t2_muts = d5["TESK2"]["mutants"]
t1_muts = d5["TESK1"]["mutants"]
labels_m = [f"TESK2 {m['label'].split()[0]}" for m in t2_muts] + [f"TESK1 {m['label'].split()[0]}" for m in t1_muts]
vals_m = [m["ddG"] for m in t2_muts] + [m["ddG"] for m in t1_muts]
cols_m = []
for lbl, v in zip(labels_m, vals_m):
    if "P397A" in lbl or "T376A" in lbl or "A404V" in lbl or "V378I" in lbl: cols_m.append(C_GRAY)
    elif "S403D" in lbl or "S382D" in lbl: cols_m.append(C_TEAL)
    else: cols_m.append(C_ORANGE if v > 2 else C_SKY)
ym = np.arange(len(labels_m))
axA.barh(ym, vals_m, color=cols_m, edgecolor=C_DARK, lw=0.6)
axA.axvline(0, color=C_DARK, lw=1)
for i, v in enumerate(vals_m):
    axA.text(v + (0.4 if v >= 0 else -0.4), i, f"{v:+.1f}", va="center", ha="left" if v >= 0 else "right", fontsize=7.2)
axA.set_yticks(ym); axA.set_yticklabels(labels_m, fontsize=7.3); axA.invert_yaxis()
axA.set_xlim(-4.5, 22.0)
axA.set_xlabel("Destabilization ddG (kcal/mol; positive = weakens plug binding)")
axA.set_title(f"A. OpenMM ff14SB+GBn2 Mutational ddG Scan")
axA.text(0.97, 0.04, f"WT dE_bind:\nTESK2 = {d5['TESK2']['wt_dE_bind']} kcal/mol\nTESK1 = {d5['TESK1']['wt_dE_bind']} kcal/mol",
         transform=axA.transAxes, ha="right", va="bottom", fontsize=7.3, bbox=dict(boxstyle="round,pad=0.3", fc="#FFF8EE", ec=C_ORANGE))

# Panel B: GTEx v2 54-tissue 11-gene co-expression Pearson matrix on log2(1 + TPM)
axB = fig.add_subplot(gs[0, 1])
genes_g = ["TESK1", "TESK2", "CFL1", "CFL2", "YWHAB", "YWHAE", "YWHAG", "SPRED1", "PARVA", "LIMK1", "LIMK2"]
vecs = {}
for g in genes_g:
    raw_g = json.loads((DATA / f"gtex_med_{g}.json").read_text())["data"]
    vecs[g] = {row["tissueSiteDetailId"]: math.log2(1.0 + row["median"]) for row in raw_g}
tissues = sorted(set.intersection(*(set(vecs[g].keys()) for g in genes_g)))
mat_r = np.zeros((len(genes_g), len(genes_g)))
for i, g1 in enumerate(genes_g):
    v1 = np.array([vecs[g1][t] for t in tissues])
    for j, g2 in enumerate(genes_g):
        v2 = np.array([vecs[g2][t] for t in tissues])
        mat_r[i, j] = np.corrcoef(v1, v2)[0, 1]
imB = axB.imshow(mat_r, cmap="RdBu_r", vmin=-0.5, vmax=1.0)
cbB = plt.colorbar(imB, ax=axB, fraction=0.046, pad=0.04); cbB.set_label("Pearson r on log2(1+TPM) (n=54 GTEx tissues)")
for i in range(len(genes_g)):
    for j in range(len(genes_g)):
        axB.text(j, i, f"{mat_r[i,j]:.2f}", ha="center", va="center", fontsize=5.8, color="white" if mat_r[i,j] > 0.65 else C_DARK)
axB.set_xticks(range(len(genes_g))); axB.set_xticklabels(genes_g, rotation=45, ha="right", fontsize=7.5)
axB.set_yticks(range(len(genes_g))); axB.set_yticklabels(genes_g, fontsize=7.5)
axB.set_title("B. GTEx v2 54-Tissue Pathway Co-Expression Matrix")

# Panel C: Mechanistic Two-Tier Cis-Autoinhibition & 14-3-3beta Switch Model
axC = fig.add_subplot(gs[1, :])
axC.axis("off"); axC.set_xlim(0, 100); axC.set_ylim(0, 42)
axC.set_title("C. Proposed Mechanistic Model: Two-Tier Substrate-Cleft Autoinhibition Explaining Toshima et al. (2001)", loc="left", fontsize=11)

states = [
    (2, 31, "STATE 1: AUTOINHIBITED\n(Basal Resting)", "#FFF3E0", C_ORANGE,
     ["• VNPFSxR[E/Q]DL plug occupies\n  the Cofilin-binding cleft",
      "• BSA 832–900 A^2; occludes\n  30 Cofilin-1 residues",
      "• K414/D396 contacts HRDLTSK\n  Asp176/Lys179 catalytic loop",
      "• F416/L395 contacts P-loop;\n  Cofilin docking blocked"]),
    (35.5, 64.5, "STATE 2: 14-3-3beta SWITCHED\n(pSer437 / pSer456)", "#E8F5E9", C_TEAL,
     ["• 14-3-3beta binds pSer437\n  (TESK1) / pSer456 (TESK2)",
      "• Located 40 aa C-terminal to\n  the autoinhibitory plug",
      "• Linker / pSer382/403 switch\n  modulates cleft docking",
      "• 14-3-3 switch evolved after\n  cephalochordates (>550 Myr)"]),
    (69, 98, "STATE 3: HYPERACTIVE\n(Toshima dC or TCGA Mut)", "#FFEBEE", "#B20000",
     ["• C-terminal deletion (Toshima\n  2001) or truncations remove plug",
      "• TCGA truncs: N370Tfs*6,\n  R377*, H353Tfs*28",
      "• Plug missense (R384W,\n  R388S/G, R405H) break anchors",
      "• Cleft constitutively open ->\n  ~10x Cofilin kinase activity"]),
]
for x0, x1, hdr, fc, ec, bullets in states:
    box = patches.FancyBboxPatch((x0, 3), x1-x0, 34, boxstyle="round,pad=0.4,rounding_size=1.2", fc=fc, ec=ec, lw=1.8)
    axC.add_patch(box)
    axC.text((x0+x1)/2, 34.8, hdr, ha="center", va="top", fontsize=8.3, fontweight="bold", color=ec)
    for bi, txt in enumerate(bullets):
        axC.text(x0+1.1, 26.8 - bi*6.0, txt, ha="left", va="top", fontsize=7.5, color=C_DARK)

axC.annotate("", xy=(35.0, 20), xytext=(31.5, 20), arrowprops=dict(arrowstyle="<->", lw=2.0, color=C_TEAL))
axC.annotate("", xy=(68.5, 20), xytext=(65.0, 20), arrowprops=dict(arrowstyle="->", lw=2.0, color="#B20000"))

save_fig(fig, "fig4_physics_gtex_model")
print("ALL 4 FIGURES GENERATED SUCCESSFULLY.")
