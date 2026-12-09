#!/usr/bin/env python3
"""Step 5: Fast Local-Shell OpenMM AMBER ff14SB + GBn2 Binding Energetics (TESK1 & TESK2),
AlphaFold 3 Server JSON Suite (af3_inputs/), and Biowulf/SLURM 250 ns Explicit-Solvent GPU MD Package (gpu_md/)."""
import json, tempfile
from pathlib import Path
import numpy as np
import openmm as mm
import openmm.app as app
import openmm.unit as unit
from pdbfixer import PDBFixer

ROOT = Path(__file__).resolve().parents[1]
TD = ROOT / "data" / "triage_tesk"
RES = ROOT / "results"
AF3_DIR = ROOT / "af3_inputs"
GPU_DIR = ROOT / "gpu_md"

# 1. Local-shell OpenMM ff14SB + GBn2 binding energetics for TESK1 & TESK2
# Include all core residues within 14.0 A (CA-CA) of any plug residue (contiguous blocks or shell)
print("=== 1. LOCAL-SHELL OPENMM AMBER ff14SB + GBn2 BINDING ENERGETICS ===", flush=True)
ff = app.ForceField("amber14-all.xml", "implicit/gbn2.xml")
plat_name = "CPU"
use_cutoff = True
try:
    _test_sys = mm.System()
    _test_sys.addParticle(12.0)
    _test_ctx = mm.Context(_test_sys, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("OpenCL"))
    del _test_ctx, _test_sys
    plat_name = "OpenCL"
    use_cutoff = False
except Exception:
    plat_name = "CPU"
    use_cutoff = True
plat = mm.Platform.getPlatformByName(plat_name)
print(f"Using OpenMM platform: {plat_name} (cutoff={'1.2 nm' if use_cutoff else 'NoCutoff'})", flush=True)

def get_shell_residues(pdb_path, core_rng, plug_rng, cutoff=15.0):
    ca = {}
    for ln in Path(pdb_path).read_text().splitlines():
        if ln.startswith("ATOM  ") and ln[12:16].strip() == "CA":
            r = int(ln[22:26])
            ca[r] = np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
    plug_ca = np.array([ca[r] for r in range(plug_rng[0], plug_rng[1]+1) if r in ca])
    shell = sorted({r for r in range(core_rng[0], core_rng[1]+1) if r in ca and np.linalg.norm(plug_ca - ca[r], axis=1).min() <= cutoff})
    return shell

def make_two_chain_shell(pdb_path, core_rng, plug_rng):
    lines = []
    for ln in Path(pdb_path).read_text().splitlines():
        if ln.startswith("ATOM  ") and core_rng[0] <= int(ln[22:26]) <= core_rng[1]:
            lines.append(ln[:21] + "A" + ln[22:])
    lines.append("TER")
    for ln in Path(pdb_path).read_text().splitlines():
        if ln.startswith("ATOM  ") and plug_rng[0] <= int(ln[22:26]) <= plug_rng[1]:
            lines.append(ln[:21] + "B" + ln[22:])
    lines.append("TER")
    lines.append("END")
    return "\n".join(lines) + "\n"

def mut_res(pdb_str, rnum, aa3):
    keep = {"N","CA","C","O","CB"} if aa3 != "GLY" else {"N","CA","C","O"}
    out = []
    for ln in pdb_str.splitlines():
        if ln.startswith("ATOM  ") and int(ln[22:26]) == rnum:
            if ln[12:16].strip() in keep:
                out.append(ln[:17] + f"{aa3:>3s}" + ln[20:])
        else:
            out.append(ln)
    return "\n".join(out) + "\n"

def sp_energy(top, pos):
    if use_cutoff:
        sys_mm = ff.createSystem(top, nonbondedMethod=app.CutoffNonPeriodic, nonbondedCutoff=1.2*unit.nanometer, constraints=app.HBonds)
    else:
        sys_mm = ff.createSystem(top, nonbondedMethod=app.NoCutoff, constraints=app.HBonds)
    sim = app.Simulation(top, sys_mm, mm.VerletIntegrator(0.001*unit.picoseconds), plat)
    sim.context.setPositions(pos)
    return sim.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole) / 4.184

def relax_and_mmgbsa(pdb_str, maxit=160):
    with tempfile.NamedTemporaryFile("w", suffix=".pdb", delete=False) as tf:
        tf.write(pdb_str); tp = tf.name
    fixer = PDBFixer(filename=tp)
    fixer.findMissingResidues(); fixer.findMissingAtoms(); fixer.addMissingAtoms(); fixer.addMissingHydrogens(7.4)
    if use_cutoff:
        sys_mm = ff.createSystem(fixer.topology, nonbondedMethod=app.CutoffNonPeriodic, nonbondedCutoff=1.2*unit.nanometer, constraints=app.HBonds)
    else:
        sys_mm = ff.createSystem(fixer.topology, nonbondedMethod=app.NoCutoff, constraints=app.HBonds)
    rf = mm.CustomExternalForce("0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
    rf.addGlobalParameter("k", 25.0 * 418.4)
    rf.addPerParticleParameter("x0"); rf.addPerParticleParameter("y0"); rf.addPerParticleParameter("z0")
    for atom in fixer.topology.atoms():
        if atom.name in ("N","CA","C","O") and atom.residue.chain.id == "A":
            pos = fixer.positions[atom.index].value_in_unit(unit.nanometer)
            rf.addParticle(atom.index, [pos[0], pos[1], pos[2]])
    sys_mm.addForce(rf)
    sim = app.Simulation(fixer.topology, sys_mm, mm.VerletIntegrator(0.001*unit.picoseconds), plat)
    sim.context.setPositions(fixer.positions)
    sim.minimizeEnergy(tolerance=10*unit.kilojoules_per_mole/unit.nanometer, maxIterations=maxit)
    min_pos = sim.context.getState(getPositions=True).getPositions()
    e_ab = sp_energy(fixer.topology, min_pos)
    mod_a = app.Modeller(fixer.topology, min_pos); mod_a.delete([c for c in fixer.topology.chains() if c.id != "A"])
    e_a = sp_energy(mod_a.topology, mod_a.positions)
    mod_b = app.Modeller(fixer.topology, min_pos); mod_b.delete([c for c in fixer.topology.chains() if c.id != "B"])
    e_b = sp_energy(mod_b.topology, mod_b.positions)
    Path(tp).unlink(missing_ok=True)
    return e_ab - (e_a + e_b)

if (RES / "05_physics_ddg.json").exists():
    physics_res = json.loads((RES / "05_physics_ddg.json").read_text())
    print("Loaded cached results/05_physics_ddg.json", flush=True)
else:
    physics_res = {}
    for gene, pdb_file, core_rng, plug_rng, mut_list in [
        ("TESK2", TD / "AF-Q96S53.pdb", (49, 313) if plat_name == "OpenCL" else (165, 285), (397, 420), [
            ("N400A (cleft H-bond)", [(400,"ALA")]),
            ("F402A (hydrophobic anchor)", [(402,"ALA")]),
            ("R405A (cleft H-bond)", [(405,"ALA")]),
            ("K414A (active-site D176 lock)", [(414,"ALA")]),
            ("Triple_NFR_AAA", [(400,"ALA"),(402,"ALA"),(405,"ALA")]),
            ("S403D (phosphomimetic switch)", [(403,"ASP")]),
            ("A404V (gnomAD AC=10 control)", [(404,"VAL")]),
            ("T397A (flank control)", [(397,"ALA")]),
        ]),
        ("TESK1", TD / "AF-Q15569.pdb", (54, 316) if plat_name == "OpenCL" else (164, 286), (376, 399), [
            ("N379A (cleft H-bond)", [(379,"ALA")]),
            ("F381A (hydrophobic anchor)", [(381,"ALA")]),
            ("R384A (cleft H-bond)", [(384,"ALA")]),
            ("D396A (K179 salt-bridge)", [(396,"ALA")]),
            ("Triple_NFR_AAA", [(379,"ALA"),(381,"ALA"),(384,"ALA")]),
            ("S382D (phosphomimetic switch)", [(382,"ASP")]),
            ("V378I (gnomAD AC=1 control)", [(378,"ILE")]),
            ("T376A (flank control)", [(376,"ALA")]),
        ]),
    ]:
        shell = get_shell_residues(pdb_file, core_rng, plug_rng, cutoff=15.0)
        wt_2ch = make_two_chain_shell(pdb_file, core_rng, plug_rng)
        de_wt = relax_and_mmgbsa(wt_2ch, maxit=160)
        print(f"\n{gene} (core={core_rng[0]}-{core_rng[1]}, {len(shell)} shell res, plug={plug_rng[0]}-{plug_rng[1]}): WT single-traj MM-GBSA dE_bind = {de_wt:.2f} kcal/mol", flush=True)
        mut_results = []
        for label, mlist in mut_list:
            mpdb = wt_2ch
            for rnum, aa3 in mlist:
                mpdb = mut_res(mpdb, rnum, aa3)
            de_m = relax_and_mmgbsa(mpdb, maxit=160)
            ddg = de_m - de_wt
            print(f"  {label:32s}: dE_bind={de_m:7.2f} kcal/mol | ddG={ddg:+6.2f} kcal/mol", flush=True)
            mut_results.append({"label": label, "dE_bind": round(de_m, 2), "ddG": round(ddg, 2)})
        physics_res[gene] = {"platform_used": plat_name, "protocol": "single_traj_MMGBSA_ff14SB_GBn2", "core_range_used": f"{core_rng[0]}-{core_rng[1]}", "n_shell_res": len(shell), "wt_dE_bind": round(de_wt, 2), "mutants": mut_results}

    (RES / "05_physics_ddg.json").write_text(json.dumps(physics_res, indent=2))

# 2. Generate AlphaFold 3 Server JSON suite (af3_inputs/)
seq1 = json.loads((TD / "Q15569_uniprot.json").read_text())["sequence"]["value"]
seq2 = json.loads((TD / "Q96S53_uniprot.json").read_text())["sequence"]["value"]
limk1_seq = json.loads((TD / "P53667_uniprot.json").read_text())["sequence"]["value"]
# Cofilin-1 (P23528) and YWHAB / 14-3-3beta (P31946)
def fetch_seq(acc):
    p = ROOT / "data" / f"{acc}_up.json"
    if not p.exists():
        import urllib.request
        p.write_text(urllib.request.urlopen(f"https://rest.uniprot.org/uniprotkb/{acc}.json", timeout=30).read().decode())
    return json.loads(p.read_text())["sequence"]["value"]

cfl1_seq = fetch_seq("P23528")
ywhab_seq = fetch_seq("P31946")

def af3_job(name, sequences):
    return [{"name": name, "modelSeeds": [1, 2], "sequences": sequences, "dialect": "alphafoldserver", "version": 1}]

jobs = {
    "job1_tesk1_atp_mg.json": af3_job("TESK1_WT_ATP_Mg", [
        {"proteinChain": {"sequence": seq1[:460], "count": 1}},
        {"ligand": {"ligand": "CCD_ATP", "count": 1}},
        {"ion": {"ion": "MG", "count": 2}},
    ]),
    "job2_tesk1_wt_vs_dplug_cofilin.json": [
        af3_job("TESK1_WT_plus_Cofilin1_ATP", [
            {"proteinChain": {"sequence": seq1[:460], "count": 1}},
            {"proteinChain": {"sequence": cfl1_seq, "count": 1}},
            {"ligand": {"ligand": "CCD_ATP", "count": 1}},
            {"ion": {"ion": "MG", "count": 1}},
        ])[0],
        af3_job("TESK1_dPlug_plus_Cofilin1_ATP", [
            {"proteinChain": {"sequence": seq1[:374], "count": 1}},
            {"proteinChain": {"sequence": cfl1_seq, "count": 1}},
            {"ligand": {"ligand": "CCD_ATP", "count": 1}},
            {"ion": {"ion": "MG", "count": 1}},
        ])[0],
    ],
    "job3_tesk1_pS437_1433beta.json": af3_job("TESK1_pSer437_1433beta_dimer", [
        {"proteinChain": {"sequence": seq1[:470], "count": 1, "modifications": [{"ptmType": "CCD_SEP", "ptmPosition": 437}]}},
        {"proteinChain": {"sequence": ywhab_seq, "count": 2}},
    ]),
    "job4_tesk2_wt_vs_tripleA_cofilin.json": [
        af3_job("TESK2_WT_plus_Cofilin1_ATP", [
            {"proteinChain": {"sequence": seq2[:480], "count": 1}},
            {"proteinChain": {"sequence": cfl1_seq, "count": 1}},
            {"ligand": {"ligand": "CCD_ATP", "count": 1}},
            {"ion": {"ion": "MG", "count": 1}},
        ])[0],
        af3_job("TESK2_N400A_F402A_R405A_Cofilin1", [
            {"proteinChain": {"sequence": seq2[:399] + "A" + seq2[400] + "A" + seq2[402:404] + "A" + seq2[405:480], "count": 1}},
            {"proteinChain": {"sequence": cfl1_seq, "count": 1}},
            {"ligand": {"ligand": "CCD_ATP", "count": 1}},
            {"ion": {"ion": "MG", "count": 1}},
        ])[0],
    ],
    "job5_limk1_negative_control.json": af3_job("LIMK1_kinase_plus_Cofilin1_ATP", [
        {"proteinChain": {"sequence": limk1_seq[320:], "count": 1}},
        {"proteinChain": {"sequence": cfl1_seq, "count": 1}},
        {"ligand": {"ligand": "CCD_ATP", "count": 1}},
        {"ion": {"ion": "MG", "count": 1}},
    ]),
}
for fn, data in jobs.items():
    (AF3_DIR / fn).write_text(json.dumps(data, indent=2))
print(f"\nWrote {len(jobs)} AlphaFold 3 Server JSON jobs to {AF3_DIR}")

# 3. Generate Biowulf/SLURM-ready 250 ns Explicit-Solvent GPU MD Package (gpu_md/)
gpu_script = '''#!/usr/bin/env python3
"""Biowulf / CUDA Explicit-Solvent MD Simulation (250 ns x 3 replicates, HMR 4 fs, AMBER ff14SB + TIP3P).
Tests stability of the C-terminal VNPFS..KIK autoinhibitory plug in TESK2 WT vs N400A/F402A/R405A vs S403D
and TESK1 WT vs N379A/F381A/R384A. Do NOT run short 200 ps CPU runs as evidence."""
import argparse
from pathlib import Path
import openmm as mm
import openmm.app as app
import openmm.unit as unit
from pdbfixer import PDBFixer

def run_md(pdb_path, out_prefix, ns=250, seed=1):
    fixer = PDBFixer(filename=str(pdb_path))
    fixer.findMissingResidues(); fixer.findMissingAtoms(); fixer.addMissingAtoms(); fixer.addMissingHydrogens(7.4)
    ff = app.ForceField("amber14-all.xml", "amber14/tip3pfb.xml")
    mod = app.Modeller(fixer.topology, fixer.positions)
    mod.addSolvent(ff, model="tip3p", padding=1.2*unit.nanometer, ionicStrength=0.15*unit.molar)
    system = ff.createSystem(mod.topology, nonbondedMethod=app.PME, nonbondedCutoff=1.0*unit.nanometer,
                             constraints=app.HBonds, hydrogenMass=4.0*unit.amu)
    system.addForce(mm.MonteCarloBarostat(1.0*unit.bar, 310.0*unit.kelvin, 25))
    integ = mm.LangevinMiddleIntegrator(310.0*unit.kelvin, 1.0/unit.picosecond, 0.004*unit.picoseconds)
    integ.setRandomNumberSeed(seed)
    plat = mm.Platform.getPlatformByName("CUDA")
    sim = app.Simulation(mod.topology, system, integ, plat, {"Precision": "mixed"})
    sim.context.setPositions(mod.positions)
    sim.minimizeEnergy(maxIterations=1000)
    sim.context.setVelocitiesToTemperature(310.0*unit.kelvin, seed)
    steps_total = int(ns * 1e6 / 4.0)
    sim.reporters.append(app.DCDReporter(f"{out_prefix}_rep{seed}.dcd", 25000))
    sim.reporters.append(app.StateDataReporter(f"{out_prefix}_rep{seed}.csv", 25000, step=True, potentialEnergy=True, temperature=True, density=True, speed=True))
    sim.step(steps_total)

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--pdb", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--ns", type=float, default=250.0)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()
    run_md(args.pdb, args.out, args.ns, args.seed)
'''
(GPU_DIR / "run_tesk_gpu_md.py").write_text(gpu_script)

sbatch_txt = '''#!/bin/bash
#SBATCH --job-name=tesk_plug_md
#SBATCH --partition=gpu
#SBATCH --gres=gpu:a100:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32g
#SBATCH --time=24:00:00
#SBATCH --array=1-3

module load openmm pdbfixer
python run_tesk_gpu_md.py --pdb TESK2_WT_49_425.pdb --out tesk2_wt --ns 250 --seed ${SLURM_ARRAY_TASK_ID}
'''
(GPU_DIR / "submit_biowulf.sbatch").write_text(sbatch_txt)
(GPU_DIR / "README.md").write_text("# GPU Explicit-Solvent MD Protocol\n- Force field: AMBER ff14SB + TIP3P, 0.15 M NaCl, 310 K, 1 bar, 4 fs HMR.\n- Run 3 x 250 ns replicates per state (TESK2 WT, N400A/F402A/R405A, S403D; TESK1 WT vs N379A/F381A/R384A) on A100 GPUs.\n")

def export_trimmed_pdb(src_pdb, start_res, end_res, muts, out_path):
    lines = []
    for ln in Path(src_pdb).read_text().splitlines():
        if ln.startswith("ATOM  "):
            r = int(ln[22:26])
            if start_res <= r <= end_res:
                lines.append(ln)
    txt = "\n".join(lines) + "\nEND\n"
    for rnum, aa3 in muts:
        txt = mut_res(txt, rnum, aa3)
    Path(out_path).write_text(txt)

export_trimmed_pdb(TD / "AF-Q96S53.pdb", 49, 425, [], GPU_DIR / "TESK2_WT_49_425.pdb")
export_trimmed_pdb(TD / "AF-Q96S53.pdb", 49, 425, [(400,"ALA"),(402,"ALA"),(405,"ALA")], GPU_DIR / "TESK2_N400A_F402A_R405A_49_425.pdb")
export_trimmed_pdb(TD / "AF-Q96S53.pdb", 49, 425, [(403,"ASP")], GPU_DIR / "TESK2_S403D_49_425.pdb")
export_trimmed_pdb(TD / "AF-Q15569.pdb", 54, 405, [], GPU_DIR / "TESK1_WT_54_405.pdb")
export_trimmed_pdb(TD / "AF-Q15569.pdb", 54, 405, [(379,"ALA"),(381,"ALA"),(384,"ALA")], GPU_DIR / "TESK1_N379A_F381A_R384A_54_405.pdb")
print("Wrote GPU MD package and starting PDBs to", GPU_DIR)
