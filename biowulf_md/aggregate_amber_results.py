#!/usr/bin/env python3
"""Aggregate Biowulf 250 ns AMBER MD cpptraj + MM/GBSA outputs into a compact JSON summary.

Uses only Python 3 standard library (zero external packages required on Biowulf).
"""
import argparse
import json
import math
from pathlib import Path

VARIANTS = ["T2_WT", "T2_NFR_AAA", "T2_F402A", "T2_A404V", "T1_WT", "T1_R384W"]


def read_col2(path: Path):
    if not path.exists():
        return []
    vals = []
    for line in path.read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        parts = s.split()
        if len(parts) >= 2:
            vals.append(float(parts[1]))
    return vals


def mean_sd(xs):
    n = len(xs)
    if n == 0:
        return 0.0, 0.0
    m = sum(xs) / n
    var = sum((x - m) ** 2 for x in xs) / max(1, n - 1) if n > 1 else 0.0
    return m, math.sqrt(var)


def parse_mmpbsa(final_dat: Path, per_frame_csv: Path):
    dg_mean, dg_sd = None, None
    if per_frame_csv.exists():
        in_delta = False
        deltas = []
        for line in per_frame_csv.read_text().splitlines():
            if "DELTA ENERGY TERMS" in line or ("DELTA" in line and "TOTAL" in line):
                in_delta = True
                continue
            if in_delta:
                if not line.strip() or line.startswith("Frame"):
                    continue
                parts = line.split(",")
                try:
                    deltas.append(float(parts[-1]))
                except ValueError:
                    if deltas:
                        break
        if deltas:
            m, s = mean_sd(deltas)
            dg_mean, dg_sd = round(m, 2), round(s, 2)

    if dg_mean is None and final_dat.exists():
        for line in final_dat.read_text().splitlines():
            if line.strip().startswith("DELTA TOTAL"):
                parts = line.split()
                if len(parts) >= 4:
                    dg_mean = round(float(parts[2]), 2)
                    dg_sd = round(float(parts[3]), 2)
                break
    return dg_mean, dg_sd


def parse_hbond_sum(hbond_avg: Path):
    if not hbond_avg.exists():
        return 0.0
    total_frac = 0.0
    for line in hbond_avg.read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        parts = s.split()
        try:
            total_frac += float(parts[4])
        except (IndexError, ValueError):
            continue
    return round(total_frac, 3)


def analyze_replicate(ana_dir: Path, var: str, rep: int):
    rmsd_core = read_col2(ana_dir / "rmsd_core.dat")
    rmsd_plug = read_col2(ana_dir / "rmsd_plug.dat")
    d_com = read_col2(ana_dir / "dist_plug_cleft_com.dat")
    if not rmsd_plug:
        return None

    n_frames = len(rmsd_plug)
    eq_idx = min(1000, n_frames // 5)
    plug_eq = rmsd_plug[eq_idx:] if len(rmsd_plug) > eq_idx else rmsd_plug
    core_eq = rmsd_core[eq_idx:] if len(rmsd_core) > eq_idx else rmsd_core
    com_eq = d_com[eq_idx:] if len(d_com) > eq_idx else d_com

    dg_mean, dg_sd = parse_mmpbsa(
        ana_dir / "mmpbsa_FINAL_RESULTS.dat",
        ana_dir / "mmpbsa_per_frame.csv",
    )
    hb_sum = parse_hbond_sum(ana_dir / "hbond_plug_avg.dat")
    stride = max(1, n_frames // 500)

    out = {
        "variant": var,
        "replicate": rep,
        "n_frames_total": n_frames,
        "ns_per_frame": 0.05,
        "total_ns": round(n_frames * 0.05, 1),
        "eq_window_ns": [round(eq_idx * 0.05, 1), round(n_frames * 0.05, 1)],
        "core_rmsd_eq_mean": round(mean_sd(core_eq)[0], 3) if core_eq else None,
        "plug_rmsd_eq_mean": round(mean_sd(plug_eq)[0], 3),
        "plug_rmsd_eq_sd": round(mean_sd(plug_eq)[1], 3),
        "plug_rmsd_eq_max": round(max(plug_eq), 3),
        "plug_bound_lt4A_pct": round(100.0 * sum(1 for x in plug_eq if x < 4.0) / len(plug_eq), 1),
        "plug_cleft_com_eq_mean": round(mean_sd(com_eq)[0], 3) if com_eq else None,
        "interchain_hbonds_avg": hb_sum,
        "mmgbsa_dG_mean": dg_mean,
        "mmgbsa_dG_sd": dg_sd,
        "plug_rmsd_trace_0p5ns": [round(rmsd_plug[i], 2) for i in range(0, n_frames, stride)],
        "plug_com_trace_0p5ns": [round(d_com[i], 2) for i in range(0, min(n_frames, len(d_com)), stride)],
    }
    if var.startswith("T2_"):
        for nm in ("dist_N400_D258", "dist_F402_P220", "dist_R405_L228", "dist_K414_D176"):
            xs = read_col2(ana_dir / f"{nm}.dat")
            if xs:
                out[f"{nm}_eq_mean"] = round(mean_sd(xs[eq_idx:] if len(xs) > eq_idx else xs)[0], 3)
    else:
        for nm in ("dist_N379_D259", "dist_F381_P221", "dist_R384_L229", "dist_D396_K179"):
            xs = read_col2(ana_dir / f"{nm}.dat")
            if xs:
                out[f"{nm}_eq_mean"] = round(mean_sd(xs[eq_idx:] if len(xs) > eq_idx else xs)[0], 3)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=Path, default=Path("."))
    args = ap.parse_args()

    res_root = args.root / "results"
    reps = []
    summary = {}

    for var in VARIANTS:
        var_reps = []
        for rep in (1, 2, 3):
            ana_dir = res_root / var / f"rep{rep}"
            if ana_dir.exists():
                r = analyze_replicate(ana_dir, var, rep)
                if r is not None:
                    reps.append(r)
                    var_reps.append(r)
        if var_reps:
            prmsd = [r["plug_rmsd_eq_mean"] for r in var_reps]
            bpct = [r["plug_bound_lt4A_pct"] for r in var_reps]
            dgs = [r["mmgbsa_dG_mean"] for r in var_reps if r["mmgbsa_dG_mean"] is not None]
            hbs = [r["interchain_hbonds_avg"] for r in var_reps]
            summary[var] = {
                "n_replicates": len(var_reps),
                "plug_rmsd_eq_reps": prmsd,
                "plug_rmsd_eq_mean": round(mean_sd(prmsd)[0], 2),
                "plug_rmsd_eq_sd": round(mean_sd(prmsd)[1], 2),
                "plug_bound_lt4A_pct_mean": round(mean_sd(bpct)[0], 1),
                "interchain_hbonds_mean": round(mean_sd(hbs)[0], 2),
                "mmgbsa_dG_mean": round(mean_sd(dgs)[0], 2) if dgs else None,
                "mmgbsa_dG_sd": round(mean_sd(dgs)[1], 2) if dgs else None,
            }

    for prefix, wt_key in [("T2_", "T2_WT"), ("T1_", "T1_WT")]:
        if wt_key in summary and summary[wt_key]["mmgbsa_dG_mean"] is not None:
            wt_dg = summary[wt_key]["mmgbsa_dG_mean"]
            for var, s in summary.items():
                if var.startswith(prefix) and s["mmgbsa_dG_mean"] is not None:
                    s["mmgbsa_ddG_vs_WT"] = round(s["mmgbsa_dG_mean"] - wt_dg, 2)

    out_path = res_root / "tesk_biowulf_md_summary.json"
    out_path.write_text(json.dumps({"summary": summary, "replicates": reps}, indent=2))
    print(f"Wrote {out_path} ({len(reps)} replicates)")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
