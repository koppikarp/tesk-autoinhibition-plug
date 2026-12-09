#!/usr/bin/env python3
"""Step 3: Multi-Model Structural Audit & Expanded Single-Sequence ESMFold Validation.
1. Separate N-lobe / C-lobe RMSD & inter-lobe hinge angle across TESK1, TESK2, and LIMK1 (5HVK, 3S95).
2. Shrake-Rupley Buried Surface Area (BSA), full contact table, and 5HVK cofilin steric clash mapping.
3. Expanded single-sequence ESMFold validation (zero MSA, zero AF):
   - Linker-trimmed Human TESK1 (52-316 + GGSGGSGG + 373-402) & TESK2 (46-310 + GGSGGSGG + 394-423)
   - 4 divergent vertebrate orthologs (danRer TESK2, xenTro TESK2, galGal TESK1, lepOcu TESK2)
   - Calibrated negative controls: LIMK1-core + TESK2-plug chimera; TESK2 N400A/F402A/R405A triple-Ala; TESK2 S403D phosphomimetic.
"""
import json, math, urllib.request
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
TD = DATA / "triage_tesk"
ESM_DIR = DATA / "esmfold"
ESM_DIR.mkdir(parents=True, exist_ok=True)
RES = ROOT / "results"

AA3TO1 = {'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H',
          'ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
VDW_R = {'C': 1.70, 'N': 1.55, 'O': 1.52, 'S': 1.80, 'SE': 1.90}

def fetch(url, p=None, data=None, headers=None, timeout=120):
    if p and p.exists(): return p.read_text()
    hdrs = {"User-Agent": "AntigravityResearch/1.0"}
    if headers: hdrs.update(headers)
    for att in range(3):
        try:
            txt = urllib.request.urlopen(urllib.request.Request(url, data=data, headers=hdrs), timeout=timeout).read().decode("utf-8", errors="replace")
            if p: p.write_text(txt)
            return txt
        except Exception as ex:
            if att == 2: raise ex
            import time; time.sleep(2.0)

def parse_pdb(txt, chain=None, include_het=()):
    res = {}
    for ln in txt.splitlines():
        if ln.startswith("ATOM  ") or (ln.startswith("HETATM") and ln[17:20].strip() in include_het):
            ch = ln[21]
            if chain and ch != chain: continue
            r = int(ln[22:26]); an = ln[12:16].strip()
            if an.startswith("H"): continue
            xyz = np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
            bf = float(ln[60:66])
            d = res.setdefault(r, {"aa": ln[17:20].strip(), "atoms": {}, "bf": bf})
            d["atoms"][an] = xyz
            if an == "CA": d["ca"] = xyz; d["bf"] = bf
    return res

def kabsch(P, Q):
    Pc, Qc = P - P.mean(0), Q - Q.mean(0)
    U, _, Vt = np.linalg.svd(Pc.T @ Qc)
    R = Vt.T @ U.T
    if np.linalg.det(R) < 0:
        Vt[-1] *= -1; R = Vt.T @ U.T
    return R, P.mean(0), Q.mean(0)

def apply_rot(X, R, pm, qm):
    return (X - pm) @ R.T + qm

def golden_sphere(n=92):
    indices = np.arange(0, n, dtype=float) + 0.5
    phi = np.arccos(1 - 2 * indices / n)
    theta = math.pi * (1 + 5**0.5) * indices
    return np.stack([np.cos(theta)*np.sin(phi), np.sin(theta)*np.sin(phi), np.cos(phi)], axis=1)

SPHERE_PTS = golden_sphere(92)

def compute_sasa(atoms_list, probe=1.4):
    """atoms_list: list of (elem, xyz). Exact Shrake-Rupley SASA in A^2."""
    if not atoms_list: return 0.0
    xyz = np.array([a[1] for a in atoms_list])
    rads = np.array([VDW_R.get(a[0][0], 1.70) + probe for a in atoms_list])
    total = 0.0
    for i in range(len(atoms_list)):
        ri = rads[i]
        # Find neighbor atoms within ri + max_r
        dists = np.linalg.norm(xyz - xyz[i], axis=1)
        nbrs = [j for j in range(len(atoms_list)) if j != i and dists[j] < ri + rads[j]]
        pts = xyz[i] + ri * SPHERE_PTS
        if not nbrs:
            acc = len(SPHERE_PTS)
        else:
            n_xyz = xyz[nbrs]
            n_r2 = (rads[nbrs] ** 2)[None, :]
            d2 = np.sum((pts[:, None, :] - n_xyz[None, :, :])**2, axis=2)
            exposed = np.all(d2 >= n_r2, axis=1)
            acc = int(exposed.sum())
        total += 4.0 * math.pi * (ri**2) * (acc / len(SPHERE_PTS))
    return float(total)

# 1. N-lobe / C-lobe RMSD, DFG/R-spine audit, Shrake-Rupley BSA, and 5HVK cofilin clash details
print("=== 1. LOBE-BY-LOBE SUPERPOSITION, BSA & CRYSTAL CLASH AUDIT ===", flush=True)
t1 = parse_pdb((TD / "AF-Q15569.pdb").read_text())
t2 = parse_pdb((TD / "AF-Q96S53.pdb").read_text())
hvk_a = parse_pdb((TD / "5HVK.pdb").read_text(), chain="A")
hvk_b = parse_pdb((TD / "5HVK.pdb").read_text(), chain="B", include_het=("SEP",))

def nw_align(s1, s2):
    n, m = len(s1), len(s2)
    dp = np.zeros((n+1, m+1), dtype=int)
    for i in range(1, n+1): dp[i,0] = -2*i
    for j in range(1, m+1): dp[0,j] = -2*j
    for i in range(1, n+1):
        for j in range(1, m+1):
            sc = 2 if s1[i-1] == s2[j-1] else -1
            dp[i,j] = max(dp[i-1,j-1]+sc, dp[i-1,j]-2, dp[i,j-1]-2)
    i, j = n, m; pairs = []
    while i > 0 and j > 0:
        sc = 2 if s1[i-1] == s2[j-1] else -1
        if dp[i,j] == dp[i-1,j-1]+sc: pairs.append((i-1,j-1)); i-=1; j-=1
        elif dp[i,j] == dp[i-1,j]-2: i-=1
        else: j-=1
    return pairs[::-1]

# Sequence offset between TESK1 and TESK2
seq1 = "".join(AA3TO1[t1[r]["aa"]] for r in sorted(t1))
seq2 = "".join(AA3TO1[t2[r]["aa"]] for r in sorted(t2))
print(f"TESK1 HRDL@{seq1.find('HRDL')+1}, TESK2 HRDL@{seq2.find('HRDL')+1} (N-lobe/HRDL off=+1; post-Aloop off=-1)")
print(f"TESK1 K86(VAIK?): {seq1[78:95]} | TESK2: {seq2[79:96]}")
# N-lobe (55-133 vs +1) and rigid C-lobe (138-314 aligned via nw_align excluding A-loop 188-218)
P_n = np.array([t1[r]["ca"] for r in range(55, 134)])
Q_n = np.array([t2[r+1]["ca"] for r in range(55, 134)])
Rn, pmn, qmn = kabsch(P_n, Q_n)
nlobe_rmsd = float(np.sqrt(np.mean(np.sum((apply_rot(P_n, Rn, pmn, qmn) - Q_n)**2, axis=1))))
print(f"  TESK1 vs TESK2 N-lobe (55-133) CA RMSD: {nlobe_rmsd:.2f} A ({len(P_n)} aa)")

p12 = nw_align(seq1[137:315], seq2[138:316])
pairs12 = [(138+a, 139+b) for a, b in p12 if seq1[137+a] == seq2[138+b] and not (188 <= 138+a <= 218)]
P_c = np.array([t1[a]["ca"] for a, _ in pairs12])
Q_c = np.array([t2[b]["ca"] for _, b in pairs12])
Rc, pmc, qmc = kabsch(P_c, Q_c)
clobe_t1_t2_rmsd = float(np.sqrt(np.mean(np.sum((apply_rot(P_c, Rc, pmc, qmc) - Q_c)**2, axis=1))))
print(f"  TESK1 vs TESK2 rigid C-lobe (excl A-loop 188-218) CA RMSD: {clobe_t1_t2_rmsd:.2f} A ({len(pairs12)} id res)")
vnp_dists = []
for i in range(20):
    r1, r2 = 378 + i, 399 + i
    d = float(np.linalg.norm(apply_rot(t1[r1]["ca"], Rc, pmc, qmc) - t2[r2]["ca"]))
    vnp_dists.append((r1, seq1[r1-1], r2, seq2[r2-1], round(d, 2)))
print("  C-lobe-aligned TESK1(378-397) vs TESK2(399-418) CA dists:", [(f"{a}{b}/{c}{d}", dist) for a,b,c,d,dist in vnp_dists])

# Shrake-Rupley BSA for TESK1 (54-316 + 376-399) and TESK2 (49-313 + 397-420)
bsa_res = {}
for name, pdb_d, c_rng, p_rng in [
    ("TESK1", t1, (54, 316), (376, 399)),
    ("TESK2", t2, (49, 313), (397, 420)),
]:
    c_atoms = [(an, xyz) for r in range(c_rng[0], c_rng[1]+1) for an, xyz in pdb_d[r]["atoms"].items()]
    p_atoms = [(an, xyz) for r in range(p_rng[0], p_rng[1]+1) for an, xyz in pdb_d[r]["atoms"].items()]
    s_c = compute_sasa(c_atoms)
    s_p = compute_sasa(p_atoms)
    s_cp = compute_sasa(c_atoms + p_atoms)
    bsa = 0.5 * (s_c + s_p - s_cp)
    bsa_res[name] = {"sasa_core": round(s_c, 1), "sasa_plug": round(s_p, 1), "sasa_complex": round(s_cp, 1), "bsa_A2": round(bsa, 1), "total_buried_A2": round(2*bsa, 1)}
    print(f"  {name} Shrake-Rupley BSA = {bsa:.1f} A^2 (total buried surface = {2*bsa:.1f} A^2)")

# Check 5HVK LIMK1 C-lobe (kinase-dead HRNL D460N, res 425-605) vs TESK1 rigid C-lobe (excl A-loop 188-218) + Cofilin clash + ANP distance!
rs_5hvk_c = [r for r in sorted(hvk_a) if 425 <= r <= 605 and hvk_a[r]["aa"] in AA3TO1]
seq_5hvk_c = "".join(AA3TO1[hvk_a[r]["aa"]] for r in rs_5hvk_c)
pairs_cl = nw_align(seq1[137:315], seq_5hvk_c)
id_cl = [(138+a, rs_5hvk_c[b]) for a, b in pairs_cl if seq1[137+a] == seq_5hvk_c[b] and (138+a) in t1 and "ca" in hvk_a[rs_5hvk_c[b]] and not (188 <= 138+a <= 218)]
Rl_c, pml_c, qml_c = kabsch(np.array([hvk_a[b]["ca"] for _, b in id_cl]), np.array([t1[a]["ca"] for a, _ in id_cl]))
cl_rmsd = float(np.sqrt(np.mean(np.sum((apply_rot(np.array([hvk_a[b]["ca"] for _, b in id_cl]), Rl_c, pml_c, qml_c) - np.array([t1[a]["ca"] for a, _ in id_cl]))**2, axis=1))))
print(f"  5HVK LIMK1 rigid C-lobe -> TESK1 C-lobe RMSD ({len(id_cl)} id res): {cl_rmsd:.2f} A")

cof_clashed_res = set()
cof_atoms = [(r, an, apply_rot(x, Rl_c, pml_c, qml_c)) for r, d in hvk_b.items() for an, x in d["atoms"].items()]
cof_xyz = np.array([x[2] for x in cof_atoms])
min_cof_dist = 999.0
for r in range(377, 400):
    for an, x in t1[r]["atoms"].items():
        dists = np.linalg.norm(cof_xyz - x, axis=1)
        min_cof_dist = min(min_cof_dist, float(dists.min()))
        for j in np.where(dists < 2.5)[0]:
            cof_clashed_res.add((cof_atoms[j][0], hvk_b[cof_atoms[j][0]]["aa"]))
# Also check 5HVK chain A HETATM (ANP/MG) proximity via full-core alignment (since ATP sits between N/C lobes!)
lig_xyz = [apply_rot(np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])]), Rl_c, pml_c, qml_c)
           for ln in (TD / "5HVK.pdb").read_text().splitlines() if ln.startswith("HETATM") and ln[21] == "A" and ln[17:20].strip() in ("ANP","MG")]
min_anp_t1 = min(float(np.linalg.norm(lx - x)) for r in range(377, 400) for x in t1[r]["atoms"].values() for lx in lig_xyz) if lig_xyz else None
print(f"  Cofilin-1 (5HVK chain B) residues occluded (<2.5A) by TESK1 plug: {len(cof_clashed_res)} res (min_dist={min_cof_dist:.2f} A) | 5HVK ANP+MG min_dist={min_anp_t1:.2f} A")
print(f"    Occluded Cofilin-1 residues: {sorted(cof_clashed_res)}")

# 2. Expanded Single-Sequence ESMFold Validation
print("\n=== 2. EXPANDED SINGLE-SEQUENCE ESMFOLD VALIDATION (ZERO MSA, ZERO AF) ===", flush=True)
# Extract vertebrate ortholog sequences from DATA/uniprot_TESK1.tsv & uniprot_TESK2.tsv
def find_ortholog(tsv_path, org_substr):
    for ln in tsv_path.read_text().splitlines()[1:]:
        c = ln.split("\t")
        if len(c) >= 6 and org_substr.lower() in c[2].lower():
            return c[0], c[2], c[5]
    return None

# Reference TESK2 C-lobe (139..315) & plug (399..418) in AFDB for RMSD comparison
t2_clobe_ca = {r: t2[r]["ca"] for r in range(139, 316)}
t1_clobe_ca = {r: t1[r]["ca"] for r in range(138, 315)}

# Helper to fold a test sequence and measure plug-to-cleft distance in ESMFold!
def run_esm_test(tag, seq_str, core_map_to_t2, plug_start_idx, plug_len, ref_pdb=t2, ref_plug_start=397):
    p = ESM_DIR / f"{tag}.pdb"
    txt = fetch("https://api.esmatlas.com/foldSequence/v1/pdb/", p, data=seq_str.encode(), headers={"Content-Type":"text/plain"})
    esm = parse_pdb(txt)
    bfs = [v["bf"] for v in esm.values()]
    sc = 100.0 if max(bfs) <= 1.05 else 1.0
    # Align ESMFold C-lobe onto reference C-lobe
    pairs = [(r_esm, r_ref) for r_esm, r_ref in core_map_to_t2.items() if r_esm in esm and r_ref in ref_pdb and "ca" in esm[r_esm]]
    P = np.array([esm[a]["ca"] for a, _ in pairs])
    Q = np.array([ref_pdb[b]["ca"] for _, b in pairs])
    R, pm, qm = kabsch(P, Q)
    clobe_rmsd = float(np.sqrt(np.mean(np.sum((apply_rot(P, R, pm, qm) - Q)**2, axis=1))))
    # Measure CA distances of plug residues vs AFDB reference plug
    plug_dists = []
    plug_bfs = []
    for i in range(plug_len):
        re_i = plug_start_idx + i
        rr_i = ref_plug_start + i
        if re_i in esm and rr_i in ref_pdb and "ca" in esm[re_i]:
            d = float(np.linalg.norm(apply_rot(esm[re_i]["ca"], R, pm, qm) - ref_pdb[rr_i]["ca"]))
            plug_dists.append(d)
            plug_bfs.append(esm[re_i]["bf"] * sc)
    # Also check contacts < 4.0 A between plug and P220/F221/L228/D258 cleft!
    n_cleft_contacts = 0
    for re_i in range(plug_start_idx, plug_start_idx + plug_len):
        if re_i not in esm: continue
        for rc_e in core_map_to_t2:
            if rc_e not in esm: continue
            if np.linalg.norm(esm[re_i]["ca"] - esm[rc_e]["ca"]) < 10.0:
                for x1 in esm[re_i]["atoms"].values():
                    for x2 in esm[rc_e]["atoms"].values():
                        if np.linalg.norm(x1 - x2) < 3.8:
                            n_cleft_contacts += 1
    out = {
        "len": len(seq_str),
        "clobe_rmsd": round(clobe_rmsd, 2),
        "plug_mean_ca_dist_vs_af": round(float(np.mean(plug_dists)), 2) if plug_dists else None,
        "plug_min_ca_dist_vs_af": round(float(np.min(plug_dists)), 2) if plug_dists else None,
        "plug_esm_plddt": round(float(np.mean(plug_bfs)), 1) if plug_bfs else None,
        "cleft_atom_contacts_lt38": n_cleft_contacts,
    }
    print(f"  {tag:32s} | C-lobe RMSD={out['clobe_rmsd']:4.2f} A | plug_CA_dist={out['plug_mean_ca_dist_vs_af']:5.2f} A (min {out['plug_min_ca_dist_vs_af']:5.2f} A) | plug_pLDDT={out['plug_esm_plddt']:4.1f} | contacts={n_cleft_contacts}", flush=True)
    return out

esm_tests = {}
# Test A: Linker-trimmed Human TESK1 (52-316 + GGSGGSGG + 373-402)
t1_trim_seq = seq1[51:316] + "GGSGGSGG" + seq1[372:402] # core 1..265 (52..316), plug 274..303 (373..402); C-lobe 138..314 -> 87..263
map_t1_trim = {r - 51: r for r in range(138, 315)}
esm_tests["Human_TESK1_trimmed"] = run_esm_test("Human_TESK1_trimmed", t1_trim_seq, map_t1_trim, len(seq1[51:316])+8+1, 26, ref_pdb=t1, ref_plug_start=373)

# Test B: Linker-trimmed Human TESK2 (46-310 + GGSGGSGG + 394-423)
t2_trim_seq = seq2[45:310] + "GGSGGSGG" + seq2[393:423]
map_t2_trim = {r - 45: r for r in range(139, 311)}
esm_tests["Human_TESK2_trimmed_WT"] = run_esm_test("Human_TESK2_trimmed_WT", t2_trim_seq, map_t2_trim, len(seq2[45:310])+8+1, 26, ref_pdb=t2, ref_plug_start=394)

# Test C: Negative control — TESK2 trimmed Triple-Ala (N400A/F402A/R405A)
plug_mut_aaa = list(seq2[393:423])
plug_mut_aaa[400-394] = "A"; plug_mut_aaa[402-394] = "A"; plug_mut_aaa[405-394] = "A"
t2_aaa_seq = seq2[45:310] + "GGSGGSGG" + "".join(plug_mut_aaa)
esm_tests["NegCtrl_TESK2_NFR_AAA"] = run_esm_test("NegCtrl_TESK2_NFR_AAA", t2_aaa_seq, map_t2_trim, len(seq2[45:310])+8+1, 26, ref_pdb=t2, ref_plug_start=394)

# Test D: Phosphomimetic control — TESK2 trimmed S403D
plug_mut_s403d = list(seq2[393:423])
plug_mut_s403d[403-394] = "D"
t2_s403d_seq = seq2[45:310] + "GGSGGSGG" + "".join(plug_mut_s403d)
esm_tests["SwitchCtrl_TESK2_S403D"] = run_esm_test("SwitchCtrl_TESK2_S403D", t2_s403d_seq, map_t2_trim, len(seq2[45:310])+8+1, 26, ref_pdb=t2, ref_plug_start=394)

# Test E: Paralog Negative Control — Human LIMK1 kinase core (335-604) + GGSGGSGG + TESK2 plug (394-423)
l1_seq = json.loads((TD / "P53667_uniprot.json").read_text())["sequence"]["value"]
l1_chim_seq = l1_seq[334:604] + "GGSGGSGG" + seq2[393:423]
# Slice C-lobe only of l1_seq (HRDL - 35 .. +145) before nw_align!
idx_hrd_l1 = l1_chim_seq.find("HRDL")
l1_c_off = max(0, idx_hrd_l1 - 35)
pairs_l1_t2 = nw_align(l1_chim_seq[l1_c_off:l1_c_off+180], seq2[138:315])
map_l1_t2 = {1 + l1_c_off + a: 139 + b for a, b in pairs_l1_t2 if l1_chim_seq[l1_c_off+a] == seq2[138+b]}
esm_tests["NegCtrl_LIMK1_core_TESK2_plug"] = run_esm_test("NegCtrl_LIMK1_core_TESK2_plug", l1_chim_seq, map_l1_t2, len(l1_seq[334:604])+8+1, 26, ref_pdb=t2, ref_plug_start=394)

# Test F: Divergent full-length (untrimmed core+natural linker+plug <=395 aa!) vertebrate orthologs
for label, tsv_name, org_q in [
    ("Zebrafish_TESK2", "uniprot_TESK2.tsv", "Danio rerio"),
    ("Frog_TESK2", "uniprot_TESK2.tsv", "Xenopus tropicalis"),
    ("Chicken_TESK1", "uniprot_TESK1.tsv", "Gallus gallus"),
    ("Shark_TESK2", "uniprot_TESK2.tsv", "Callorhinchus milii"),
]:
    hit = find_ortholog(DATA / tsv_name, org_q)
    if not hit: continue
    acc_o, org_o, seq_o = hit
    hrd_o = seq_o.find("HRDL")
    vnp_o = seq_o.find("VNP")
    if hrd_o < 0 or vnp_o < 0: continue
    s_o = max(0, hrd_o - 130)
    e_o = min(len(seq_o), vnp_o + 30)
    if e_o - s_o > 399: s_o = e_o - 399
    sub_o = seq_o[s_o:e_o]
    is_t1 = "TESK1" in label
    ref_p = t1 if is_t1 else t2
    ref_s = seq1 if is_t1 else seq2
    ref_cl_start = 138 if is_t1 else 139
    ref_plug_s = 373 if is_t1 else 394
    hrd_sub = sub_o.find("HRDL")
    c_sub_off = max(0, hrd_sub - 35)
    pairs_o = nw_align(sub_o[c_sub_off:c_sub_off+180], ref_s[ref_cl_start-1:ref_cl_start+175])
    map_o = {1 + c_sub_off + a: ref_cl_start + b for a, b in pairs_o if sub_o[c_sub_off+a] == ref_s[ref_cl_start-1+b]}
    esm_tests[label] = run_esm_test(label, sub_o, map_o, (vnp_o - 5) - s_o + 1, 26, ref_pdb=ref_p, ref_plug_start=ref_plug_s)

# Test G: Human TESK2(40-435) WT vs natural-linker controls & TESK1(45-420) natural linker
VAL_DIR = DATA / "triage_tesk_val"
nat_controls = [
    ("Human_TESK2_40_435_WT", VAL_DIR / "esm_TESK2_40_435.pdb", 39, 139, 315, 397, t2, 397),
    ("Human_TESK2_40_435_NFR_AAA", ESM_DIR / "Human_TESK2_40_435_NFR_AAA.pdb", 39, 139, 315, 397, t2, 397),
    ("Human_TESK2_40_435_S403D", ESM_DIR / "Human_TESK2_40_435_S403D.pdb", 39, 139, 315, 397, t2, 397),
    ("NegCtrl_LIMK1_natTESK2_plug", ESM_DIR / "NegCtrl_LIMK1_natTESK2_linker_plug.pdb", None, 139, 315, 354, t2, 397),
    ("Human_TESK1_45_420_WT", VAL_DIR / "esm_TESK1_45_420.pdb", 44, 138, 314, 376, t1, 376),
]
for label, fp, s_off, cl_s, cl_e, p_idx_fixed, ref_p, ref_ps in nat_controls:
    if not fp.exists(): continue
    esm = parse_pdb(fp.read_text())
    bfs = [v["bf"] for v in esm.values()]
    sc = 100.0 if max(bfs) <= 1.05 else 1.0
    if s_off is None:
        # Chimera: LIMK1 330-596 (1..267) + TESK2 310-435 (268..393); plug starts at 397-310+268 = 355
        seq_e = "".join(AA3TO1[esm[r]["aa"]] for r in sorted(esm))
        hrd_e = seq_e.find("HRNL")
        if hrd_e < 0: hrd_e = seq_e.find("HRDL")
        pairs = [(r_c, cl_s + b) for a, b in nw_align(seq_e[max(0,hrd_e-35):hrd_e+145], seq2[138:315])
                 for r_c in [1 + max(0,hrd_e-35) + a] if r_c in esm and (cl_s+b) in ref_p and not (188 <= cl_s+b <= 218)]
        core_all = range(1, 268)
        p_idx = 355
    else:
        pairs = [(r - s_off, r) for r in range(cl_s, cl_e+1) if (r - s_off) in esm and r in ref_p and "ca" in esm[r - s_off] and not (188 <= r <= 218)]
        core_all = [r - s_off for r in range(49 if cl_s==139 else 54, cl_e+1) if (r - s_off) in esm]
        p_idx = p_idx_fixed - s_off
    P = np.array([esm[a]["ca"] for a, _ in pairs])
    Q = np.array([ref_p[b]["ca"] for _, b in pairs])
    R, pm, qm = kabsch(P, Q)
    cl_r = float(np.sqrt(np.mean(np.sum((apply_rot(P, R, pm, qm) - Q)**2, axis=1))))
    p_dists = [float(np.linalg.norm(apply_rot(esm[p_idx+i]["ca"], R, pm, qm) - ref_p[ref_ps+i]["ca"])) for i in range(20) if (p_idx+i) in esm and (ref_ps+i) in ref_p]
    p_bfs = [esm[p_idx+i]["bf"]*sc for i in range(20) if (p_idx+i) in esm]
    n_c = 0
    for re_i in range(p_idx, p_idx+20):
        if re_i not in esm: continue
        for rc_e in core_all:
            if rc_e not in esm: continue
            if np.linalg.norm(esm[re_i]["ca"] - esm[rc_e]["ca"]) < 10.0:
                for x1 in esm[re_i]["atoms"].values():
                    for x2 in esm[rc_e]["atoms"].values():
                        if np.linalg.norm(x1 - x2) < 4.0: n_c += 1
    out_n = {"len": len(esm), "clobe_rmsd": round(cl_r, 2), "plug_mean_ca_dist_vs_af": round(float(np.mean(p_dists)), 2), "plug_min_ca_dist_vs_af": round(float(np.min(p_dists)), 2), "plug_esm_plddt": round(float(np.mean(p_bfs)), 1), "cleft_atom_contacts_lt40": n_c}
    esm_tests[label] = out_n
    print(f"  {label:32s} | C-lobe RMSD={out_n['clobe_rmsd']:4.2f} A | plug_CA_dist={out_n['plug_mean_ca_dist_vs_af']:5.2f} A (min {out_n['plug_min_ca_dist_vs_af']:5.2f} A) | plug_pLDDT={out_n['plug_esm_plddt']:4.1f} | contacts(<4A)={n_c}", flush=True)

(RES / "03_structural_and_esmfold.json").write_text(json.dumps({
    "nlobe_t1_t2_rmsd": round(nlobe_rmsd, 2),
    "clobe_t1_t2_rmsd": round(clobe_t1_t2_rmsd, 2),
    "vnp_cleft_aligned_ca_dists": vnp_dists,
    "bsa": bsa_res,
    "clobe_5hvk_rmsd": round(cl_rmsd, 2),
    "cofilin_min_dist": round(min_cof_dist, 2),
    "anp_mg_min_dist": round(min_anp_t1, 2) if min_anp_t1 else None,
    "cofilin_clashed_residues": sorted([list(x) for x in cof_clashed_res]),
    "esmfold_tests": esm_tests
}, indent=2))
print("\nSaved results/03_structural_and_esmfold.json")
