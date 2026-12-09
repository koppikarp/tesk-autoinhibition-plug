#!/usr/bin/env python3
"""Step 7: Extract compact 4.5 us Biowulf explicit-solvent AMBER MD summary,
bipartite subsite RMSFs, MM/GBSA decompositions, time-window drifts, and Welch tests
directly from biowulf_md/tesk_biowulf_md_results.tar into results/06_biowulf_md_analysis.json."""
import json
import tarfile
from pathlib import Path
import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
TAR_PATH = ROOT / "biowulf_md" / "tesk_biowulf_md_results.tar"
OUT_PATH = ROOT / "results" / "06_biowulf_md_analysis.json"

VARIANTS = ["T2_WT", "T2_A404V", "T2_F402A", "T2_NFR_AAA", "T1_WT", "T1_R384W"]

with tarfile.open(TAR_PATH) as tf:
    base = json.loads(tf.extractfile("results/tesk_biowulf_md_summary.json").read().decode())

    # Subsite RMSFs, MM/GBSA decompositions, and time-window RMSDs per replicate
    mmpbsa_decomp = {}
    subsite_rmsf = {}
    window_drift = {}

    for var in VARIANTS:
        mmpbsa_decomp[var] = []
        subsite_rmsf[var] = []
        window_drift[var] = []

        for rep in (1, 2, 3):
            # 1. RMSF per residue
            rmsf_txt = tf.extractfile(f"results/{var}/rep{rep}/rmsf_ca.dat").read().decode()
            rm = {}
            for ln in rmsf_txt.splitlines():
                s = ln.strip()
                if not s or s.startswith("#"):
                    continue
                p = s.split()
                rm[int(float(p[0]))] = float(p[1])
            if var.startswith("T2_"):
                vnp_rng, kik_rng = range(268, 279), range(279, 287)
            else:
                vnp_rng, kik_rng = range(266, 277), range(277, 285)
            subsite_rmsf[var].append({
                "rep": rep,
                "vnpfs_dl_rmsf": round(float(np.mean([rm[i] for i in vnp_rng])), 3),
                "ggkik_d_rmsf": round(float(np.mean([rm[i] for i in kik_rng])), 3),
            })

            # 2. MM/GBSA energy decomposition
            mp_txt = tf.extractfile(f"results/{var}/rep{rep}/mmpbsa_FINAL_RESULTS.dat").read().decode()
            terms = {}
            in_diff = False
            for ln in mp_txt.splitlines():
                if "Differences (Complex - Receptor - Ligand)" in ln:
                    in_diff = True
                    continue
                if in_diff:
                    for k in ("VDWAALS", "EEL", "EGB", "ESURF", "DELTA G gas", "DELTA G solv", "DELTA TOTAL"):
                        if ln.strip().startswith(k):
                            parts = ln.strip()[len(k):].split()
                            if parts:
                                terms[k] = round(float(parts[0]), 2)
            mmpbsa_decomp[var].append({"rep": rep, **terms})

            # 3. Time-window RMSD drift (0-50, 50-150, 150-250 ns)
            rp_txt = tf.extractfile(f"results/{var}/rep{rep}/rmsd_plug.dat").read().decode()
            vals = [float(l.split()[1]) for l in rp_txt.splitlines() if l.strip() and not l.startswith("#")]
            window_drift[var].append({
                "rep": rep,
                "ns_0_50": round(float(np.mean(vals[:1000])), 3),
                "ns_50_150": round(float(np.mean(vals[1000:3000])), 3),
                "ns_150_250": round(float(np.mean(vals[3000:])), 3),
            })

# Aggregate variant-level stats and Welch t-tests
def _by_var(v, key):
    return [r[key] for r in base["replicates"] if r["variant"] == v]

wt_rmsd = _by_var("T2_WT", "plug_rmsd_eq_mean")
a4_rmsd = _by_var("T2_A404V", "plug_rmsd_eq_mean")
nfr_rmsd = _by_var("T2_NFR_AAA", "plug_rmsd_eq_mean")

wt_bnd = _by_var("T2_WT", "plug_bound_lt4A_pct")
a4_bnd = _by_var("T2_A404V", "plug_bound_lt4A_pct")
nfr_bnd = _by_var("T2_NFR_AAA", "plug_bound_lt4A_pct")

t1_wt_rmsd = _by_var("T1_WT", "plug_rmsd_eq_mean")
t1_rw_rmsd = _by_var("T1_R384W", "plug_rmsd_eq_mean")

# Subsite means & SDs
subsite_summary = {}
decomp_summary = {}
drift_summary = {}
for var in VARIANTS:
    vr = [x["vnpfs_dl_rmsf"] for x in subsite_rmsf[var]]
    kr = [x["ggkik_d_rmsf"] for x in subsite_rmsf[var]]
    subsite_summary[var] = {
        "vnpfs_dl_mean": round(float(np.mean(vr)), 2),
        "vnpfs_dl_sd": round(float(np.std(vr, ddof=1)), 2),
        "ggkik_d_mean": round(float(np.mean(kr)), 2),
        "ggkik_d_sd": round(float(np.std(kr, ddof=1)), 2),
    }
    decomp_summary[var] = {
        k: {
            "mean": round(float(np.mean([x[k] for x in mmpbsa_decomp[var] if k in x])), 2),
            "sd": round(float(np.std([x[k] for x in mmpbsa_decomp[var] if k in x], ddof=1)), 2),
        }
        for k in ("VDWAALS", "EEL", "EGB", "ESURF", "DELTA TOTAL")
    }
    drift_summary[var] = {
        w: round(float(np.mean([x[w] for x in window_drift[var]])), 2)
        for w in ("ns_0_50", "ns_50_150", "ns_150_250")
    }

# Also compute variant-mean +/- SD 0.5-ns RMSD traces for Figure 4B
traces = {}
for var in VARIANTS:
    arr = np.array([r["plug_rmsd_trace_0p5ns"] for r in base["replicates"] if r["variant"] == var])
    traces[var] = {
        "ns": [round(0.5 * i, 1) for i in range(arr.shape[1])],
        "mean": [round(float(x), 3) for x in arr.mean(axis=0)],
        "sd": [round(float(x), 3) for x in arr.std(axis=0, ddof=1)],
    }

welch = {
    "T2_WT_vs_NFR_AAA_plug_rmsd_p": float(stats.ttest_ind(wt_rmsd, nfr_rmsd, equal_var=False).pvalue),
    "T2_WT_plus_A404V_vs_NFR_AAA_plug_rmsd_p": float(stats.ttest_ind(wt_rmsd + a4_rmsd, nfr_rmsd, equal_var=False).pvalue),
    "T2_WT_vs_NFR_AAA_bound_lt4A_p": float(stats.ttest_ind(wt_bnd, nfr_bnd, equal_var=False).pvalue),
    "T2_WT_plus_A404V_vs_NFR_AAA_bound_lt4A_p": float(stats.ttest_ind(wt_bnd + a4_bnd, nfr_bnd, equal_var=False).pvalue),
    "T2_WT_vs_T1_WT_plug_rmsd_p": float(stats.ttest_ind(wt_rmsd, t1_wt_rmsd, equal_var=False).pvalue),
    "T1_WT_vs_T1_R384W_plug_rmsd_p": float(stats.ttest_ind(t1_wt_rmsd, t1_rw_rmsd, equal_var=False).pvalue),
}

out = {
    "summary": base["summary"],
    "replicates": [{k: v for k, v in r.items() if not k.endswith("_trace_0p5ns")} for r in base["replicates"]],
    "traces_0p5ns": traces,
    "subsite_rmsf_summary": subsite_summary,
    "subsite_rmsf_replicates": subsite_rmsf,
    "mmpbsa_decomp_summary": decomp_summary,
    "window_drift_summary": drift_summary,
    "welch_tests": welch,
}

OUT_PATH.write_text(json.dumps(out, indent=2))
print("Wrote", OUT_PATH)
print("Welch tests:", json.dumps(welch, indent=2))
print("Subsite RMSF summary:", json.dumps(subsite_summary, indent=2))
