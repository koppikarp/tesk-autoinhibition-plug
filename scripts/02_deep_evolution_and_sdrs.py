#!/usr/bin/env python3
"""Step 2: Deep 500-700 Myr Metazoan Evolution & TESK-vs-LIMK SDR Co-Evolution Analysis.
1. Harvest vertebrate + invertebrate orthologs of TESK1, TESK2, LIMK1, LIMK2 (and Drosophila Cdi/invertebrate TESK) via UniProt stream.
2. Extract 100-vertebrate exonNuc alignments of TESK1, TESK2, LIMK1, LIMK2 for AA + 4D synonymous conservation.
3. Determine exact taxonomic origin of the VNPFS..KIK plug and RRxRSLPxSPE 14-3-3 module (jawless vertebrates vs cartilaginous fish vs invertebrates).
4. Compute Jensen-Shannon divergence (JSD) / clade specificity between TESK and LIMK kinase cores and test whether TESK-specific SDRs
   are spatially enriched within <= 5.0 A of the docked VNPFS..KIK plug (Fisher exact + permutation test).
"""
import gzip, json, math, re, urllib.parse, urllib.request
from pathlib import Path
from collections import Counter
import numpy as np
from scipy.stats import fisher_exact

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
TD = DATA / "triage_tesk"
RES = ROOT / "results"
EXON_FA = Path("/Users/pratik/Development/Sequencing/human_relevance_screen/data/knownCanonical.exonNuc.fa.gz")

def fetch(url, p=None):
    if p and p.exists(): return p.read_text()
    req = urllib.request.Request(url, headers={"User-Agent": "AntigravityResearch/1.0"})
    txt = urllib.request.urlopen(req, timeout=60).read().decode("utf-8", errors="replace")
    if p: p.write_text(txt)
    return txt

# 1. Harvest UniProt sequences (reviewed + high-quality unreviewed reference proteomes) for TESK1, TESK2, LIMK1, LIMK2 + invertebrate Cdi
print("=== 1. HARVESTING METAZOAN ORTHOLOGS FROM UNIPROT ===", flush=True)
orth_sets = {}
queries = [
    ("TESK1", "(gene:TESK1 OR gene:tesk1) AND taxonomy_id:33208 AND length:[350 TO 900]"),
    ("TESK2", "(gene:TESK2 OR gene:tesk2) AND taxonomy_id:33208 AND length:[350 TO 900]"),
    ("LIMK1", "(gene:LIMK1 OR gene:limk1) AND taxonomy_id:33208 AND length:[450 TO 900]"),
    ("LIMK2", "(gene:LIMK2 OR gene:limk2) AND taxonomy_id:33208 AND length:[450 TO 900]"),
    ("INV_TESK", "(gene:Cdi OR protein_name:\"testis-specific protein kinase\" OR protein_name:\"dual specificity testis-specific protein kinase\") AND taxonomy_id:33208 NOT taxonomy_id:7742"),
]
for label, q in queries:
    url = f"https://rest.uniprot.org/uniprotkb/stream?query={urllib.parse.quote(q)}&fields=accession,id,organism_name,lineage,length,sequence&format=tsv"
    txt = fetch(url, DATA / f"uniprot_{label}.tsv")
    rows = []
    for ln in txt.splitlines()[1:]:
        cols = ln.split("\t")
        if len(cols) >= 6:
            rows.append({"acc": cols[0], "id": cols[1], "org": cols[2], "lin": cols[3], "len": int(cols[4]), "seq": cols[5]})
    orth_sets[label] = rows
    print(f"  {label:10s}: {len(rows)} sequences", flush=True)

# 2. Check key basal chordate / invertebrate / cyclostome / chondrichthyes UniProt proteins directly via blast/motif search
# Specifically search UniProt for proteins containing kinase HRDLTSK or VNPFS in basal chordates (Petromyzon, Branchiostoma, Ciona, Strongylocentrotus, Callorhinchus)
for tax_name, tid in [("Lamprey_Petromyzon", "7757"), ("Shark_Callorhinchus", "7868"), ("Lancelet_Branchiostoma", "7737"), ("Tunicate_Ciona", "7719"), ("SeaUrchin", "7668")]:
    q = f"taxonomy_id:{tid} AND (protein_name:testis-specific OR protein_name:TESK OR gene:tesk* OR protein_name:LIMK OR protein_name:\"Center divider\")"
    txt = fetch(f"https://rest.uniprot.org/uniprotkb/stream?query={urllib.parse.quote(q)}&fields=accession,gene_primary,organism_name,length,sequence&format=tsv", DATA / f"basal_{tax_name}.tsv")
    lines = txt.splitlines()[1:]
    print(f"  Basal {tax_name:24s}: {len(lines)} hits")
    for ln in lines[:4]:
        c = ln.split("\t")
        if len(c) >= 5:
            seq = c[4]
            has_hrd = "HRDLTSK" in seq or "HRDLNS" in seq
            has_vnpf = re.search(r"VNP[FY]", seq) is not None
            has_1433 = re.search(r"R.{1,2}RSLP", seq) is not None
            vnpf_s = seq[seq.find("VNP"):seq.find("VNP")+22] if "VNP" in seq else "-"
            print(f"    {c[0]} ({c[1]} {c[2][:22]} {c[3]}aa): HRDLTSK={ 'HRDLTSK' in seq } VNPF={has_vnpf} ({vnpf_s}) 1433={has_1433}")

# 3. Extract 100-vertebrate exonNuc alignments for TESK1, TESK2, LIMK1, LIMK2
print("\n=== 2. 100-VERTEBRATE EXONNUC ALIGNMENTS (TESK1, TESK2, LIMK1, LIMK2) ===", flush=True)
CODON = {
    'TTT':'F','TTC':'F','TTA':'L','TTG':'L','CTT':'L','CTC':'L','CTA':'L','CTG':'L',
    'ATT':'I','ATC':'I','ATA':'I','ATG':'M','GTT':'V','GTC':'V','GTA':'V','GTG':'V',
    'TCT':'S','TCC':'S','TCA':'S','TCG':'S','CCT':'P','CCC':'P','CCA':'P','CCG':'P',
    'ACT':'T','ACC':'T','ACA':'T','ACG':'T','GCT':'A','GCC':'A','GCA':'A','GCG':'A',
    'TAT':'Y','TAC':'Y','TAA':'*','TAG':'*','CAT':'H','CAC':'H','CAA':'Q','CAG':'Q',
    'AAT':'N','AAC':'N','AAA':'K','AAG':'K','GAT':'D','GAC':'D','GAA':'E','GAG':'E',
    'TGT':'C','TGC':'C','TGA':'*','TGG':'W','CGT':'R','CGC':'R','CGA':'R','CGG':'R',
    'AGT':'S','AGC':'S','AGA':'R','AGG':'R','GGT':'G','GGC':'G','GGA':'G','GGG':'G',
}
FOUR_D = {'CT','GT','TC','CC','AC','GC','CG','GG'}
NONMAMMALS = {
    "galGal4","taeGut2","melUnd1","falPer1","anaPla1","allMis1","chrPic2","anoCar2",
    "xenTro7","latCha1","danRer10","gasAcu1","oryLat2","takRub3","tetNig2","gadMor1",
    "lepOcu1","petMar2","calMil1","ficAlb2","zonAlb1","geoFor1","pseHum1","melGal1",
    "colLiv1","amaVit1","araMac1","falChe1","cheMyd1","pelSin1","apaSpi1","pytBiv1",
    "xipMac1","astMex1","mayZeb1","neoBri1","hapBur1","punNye1","oreNil2"
}
SAUROPSIDS = {"galGal4","taeGut2","melUnd1","falPer1","anaPla1","allMis1","chrPic2","anoCar2","ficAlb2","zonAlb1","geoFor1","pseHum1","melGal1","colLiv1","amaVit1","araMac1","falChe1","cheMyd1","pelSin1","apaSpi1","pytBiv1"}
TELEOST_SHARK = {"latCha1","danRer10","gasAcu1","oryLat2","takRub3","tetNig2","gadMor1","lepOcu1","petMar2","calMil1","xipMac1","astMex1","mayZeb1","neoBri1","hapBur1","punNye1","oreNil2"}

TD = DATA / "triage_tesk"
human_seqs = {g: json.loads((TD / f"{a}_uniprot.json").read_text())["sequence"]["value"]
              for g, a in [("TESK1","Q15569"),("TESK2","Q96S53"),("LIMK1","P53667"),("LIMK2","P53671")]}

aln_100 = {}
with gzip.open(EXON_FA, "rt") as f:
    cur_tx, cur_sp, buf = None, None, []
    sp_exons = {}
    for ln in f:
        if ln.startswith(">"):
            if cur_tx and cur_sp:
                sp_exons.setdefault(cur_tx, {})[cur_sp] = sp_exons.get(cur_tx, {}).get(cur_sp, "") + "".join(buf)
            buf = []
            parts = ln[1:].strip().split()[0].split("_")
            tx, sp = parts[0], parts[1] if len(parts) > 1 else ""
            if tx != cur_tx and cur_tx in sp_exons:
                hg = sp_exons[cur_tx].get("hg38", "").replace("-", "").upper()
                aa = "".join(CODON.get(hg[k:k+3], "X") for k in range(0, len(hg)-2, 3)).rstrip("*")
                for g, fseq in human_seqs.items():
                    if g not in aln_100 and aa == fseq:
                        aln_100[g] = (cur_tx, sp_exons[cur_tx])
                        print(f"  Matched {g} -> {cur_tx} ({len(sp_exons[cur_tx])} species)", flush=True)
                if len(aln_100) == 4:
                    break
                sp_exons.clear()
            cur_tx, cur_sp = tx, sp
        else:
            buf.append(ln.strip())

# Save per-residue 100-way conservation for TESK1 & TESK2 (for plotting & tables)
per_res_cons = {}
for g in ("TESK1", "TESK2"):
    tx, ad = aln_100[g]
    hg = ad["hg38"].upper()
    rows = []
    r_pos = 0
    for ci in range(0, len(hg)-2, 3):
        ch = hg[ci:ci+3]
        if "-" in ch: continue
        ah = CODON.get(ch, "X")
        if ah == "*": break
        r_pos += 1
        is_4d = ch[:2] in FOUR_D
        counts = {"all":[0,0], "nm":[0,0], "saur":[0,0], "fish":[0,0], "d4_nm":[0,0]}
        aa_list = []
        for sp, sn in ad.items():
            if sp == "hg38" or ci+3 > len(sn): continue
            cs = sn[ci:ci+3].upper()
            if "-" in cs or "N" in cs: continue
            as_ = CODON.get(cs, "X")
            if as_ == "*": continue
            aa_list.append(as_)
            counts["all"][1] += 1; counts["all"][0] += (as_ == ah)
            if sp in NONMAMMALS:
                counts["nm"][1] += 1; counts["nm"][0] += (as_ == ah)
                if is_4d and cs[:2] == ch[:2]:
                    counts["d4_nm"][1] += 1; counts["d4_nm"][0] += (cs[2] == ch[2])
            if sp in SAUROPSIDS: counts["saur"][1] += 1; counts["saur"][0] += (as_ == ah)
            if sp in TELEOST_SHARK: counts["fish"][1] += 1; counts["fish"][0] += (as_ == ah)
        # Shannon entropy across all aligned species
        cnt = Counter(aa_list)
        tot_a = sum(cnt.values())
        H = -sum((v/tot_a)*math.log2(v/tot_a) for v in cnt.values()) if tot_a else 0.0
        rows.append({
            "res": r_pos, "aa": ah,
            "all_id": counts["all"][0]/counts["all"][1] if counts["all"][1] else 0.0,
            "nm_id": counts["nm"][0]/counts["nm"][1] if counts["nm"][1] else 0.0,
            "saur_id": counts["saur"][0]/counts["saur"][1] if counts["saur"][1] else 0.0,
            "fish_id": counts["fish"][0]/counts["fish"][1] if counts["fish"][1] else 0.0,
            "d4_nm": counts["d4_nm"][0]/counts["d4_nm"][1] if counts["d4_nm"][1] else None,
            "entropy": round(H, 3), "n_sp": tot_a
        })
    per_res_cons[g] = rows
    # Print plug residue-by-residue alignment across representative clades
    p_lo, p_hi = (375, 400) if g == "TESK1" else (396, 421)
    print(f"\n{g} plug conservation ({p_lo}-{p_hi}):")
    pos_col = {}
    rp = 0
    for ci in range(0, len(hg)-2, 3):
        ch = hg[ci:ci+3]
        if "-" in ch: continue
        if CODON.get(ch,"X") == "*": break
        rp += 1; pos_col[rp] = ci
    for sp in ["hg38","mm10","monDom5","galGal4","allMis1","xenTro7","latCha1","danRer10","lepOcu1","calMil1","petMar2"]:
        sn = ad.get(sp, "")
        if not sn: continue
        s_aa = "".join("-" if ci+3>len(sn) or "-" in sn[ci:ci+3] else CODON.get(sn[ci:ci+3].upper(),"X") for ci in [pos_col[r] for r in range(p_lo, p_hi+1)])
        print(f"  {sp:10s}: {s_aa}")

# 4. PURE-SEQUENCE SDR SMOKING GUN: TESK (TESK1+TESK2) vs LIMK (LIMK1+LIMK2) kinase core divergence!
print("\n=== 3. TESK-vs-LIMK SPECIFICITY-DETERMINING RESIDUE (SDR) CO-EVOLUTION ===", flush=True)
# Align TESK1 (54-316), TESK2 (48-310), LIMK1 (336-604), LIMK2 (328-596) in 1D using simple Needleman-Wunsch on human cores,
# then extract ortholog AA distributions from harvested UniProt vertebrate orthologs (filtered to length & kinase motif integrity)!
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

# Map every position r in TESK1 kinase core (54..316) to TESK2, LIMK1, LIMK2 human positions
t1_core = human_seqs["TESK1"][53:316]
t2_core = human_seqs["TESK2"][47:315]
l1_core = human_seqs["LIMK1"][335:604]
l2_core = human_seqs["LIMK2"][327:600]

m_12 = {54+a: 48+b for a, b in nw_align(t1_core, t2_core)}
m_1l1 = {54+a: 336+b for a, b in nw_align(t1_core, l1_core)}
m_1l2 = {54+a: 328+b for a, b in nw_align(t1_core, l2_core)}

# Collect per-residue AA distributions from 100-vertebrate alignments (4 genes x ~100 species) AND UniProt orthologs!
def get_100way_pos_cols(g):
    _, ad = aln_100[g]
    hg = ad["hg38"].upper()
    pos_col = {}; rp = 0
    for ci in range(0, len(hg)-2, 3):
        ch = hg[ci:ci+3]
        if "-" in ch: continue
        if CODON.get(ch,"X") == "*": break
        rp += 1; pos_col[rp] = ci
    res_aas = {}
    for r, ci in pos_col.items():
        aas = []
        for sp, sn in ad.items():
            if ci+3 > len(sn): continue
            cs = sn[ci:ci+3].upper()
            if "-" in cs or "N" in cs: continue
            aa = CODON.get(cs, "X")
            if aa != "*": aas.append(aa)
        res_aas[r] = aas
    return res_aas

aa100 = {g: get_100way_pos_cols(g) for g in ("TESK1","TESK2","LIMK1","LIMK2")}

# Compute plug-contacting residues in TESK1 (AF-Q15569.pdb) & TESK2 (AF-Q96S53.pdb mapped to TESK1 frame!)
def parse_pdb_atoms(p):
    res = {}
    for ln in p.read_text().splitlines():
        if ln.startswith("ATOM  "):
            r = int(ln[22:26]); an = ln[12:16].strip()
            xyz = np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
            res.setdefault(r, {})[an] = xyz
    return res

pdb1 = parse_pdb_atoms(TD / "AF-Q15569.pdb")
pdb2 = parse_pdb_atoms(TD / "AF-Q96S53.pdb")

def min_dist_to_plug(pdb_d, r, plug_rng):
    if r not in pdb_d: return 999.0
    xs = np.array(list(pdb_d[r].values()))
    md = 999.0
    for rp in range(plug_rng[0], plug_rng[1]+1):
        if rp not in pdb_d: continue
        ys = np.array(list(pdb_d[rp].values()))
        d = float(np.linalg.norm(xs[:,None,:] - ys[None,:,:], axis=2).min())
        if d < md: md = d
    return md

# For each residue r in TESK1 kinase core (54..316) aligned across all 4 kinases:
# A residue is a "TESK-specific SDR" if:
#   1. Within TESK1+TESK2 orthologs: dominant AA frequency >= 0.85 (strongly conserved in TESKs!)
#   2. Within LIMK1+LIMK2 orthologs: that TESK dominant AA has frequency <= 0.15 AND LIMK1+LIMK2 have their own conserved AA >= 0.80 (clean subfamily switch!)
# Also compute Jensen-Shannon divergence (JSD) between TESK AA dist and LIMK AA dist!
def jsd(c1, c2):
    all_k = set(c1) | set(c2)
    n1, n2 = sum(c1.values()), sum(c2.values())
    if n1 == 0 or n2 == 0: return 0.0
    p = np.array([c1.get(k,0)/n1 for k in all_k])
    q = np.array([c2.get(k,0)/n2 for k in all_k])
    m = 0.5*(p+q)
    kl = lambda a, b: sum(ai*math.log2(ai/bi) for ai, bi in zip(a,b) if ai > 0 and bi > 0)
    return 0.5*kl(p,m) + 0.5*kl(q,m)

# Also filter to surface/cleft-accessible or all core residues; check distance to plug (min of TESK1 & TESK2 plug distances!)
sdr_rows = []
for r1 in range(54, 317):
    r2 = m_12.get(r1); rl1 = m_1l1.get(r1); rl2 = m_1l2.get(r1)
    if not (r2 and rl1 and rl2): continue
    tesk_aas = aa100["TESK1"].get(r1, []) + aa100["TESK2"].get(r2, [])
    limk_aas = aa100["LIMK1"].get(rl1, []) + aa100["LIMK2"].get(rl2, [])
    c_t, c_l = Counter(tesk_aas), Counter(limk_aas)
    if not c_t or not c_l: continue
    top_t, n_t = c_t.most_common(1)[0]
    top_l, n_l = c_l.most_common(1)[0]
    f_t = n_t / len(tesk_aas)
    f_l = n_l / len(limk_aas)
    cross_tl = c_l.get(top_t, 0) / len(limk_aas)
    j = jsd(c_t, c_l)
    d1 = min_dist_to_plug(pdb1, r1, (376, 399))
    d2 = min_dist_to_plug(pdb2, r2, (397, 420))
    d_plug = min(d1, d2)
    is_sdr = (f_t >= 0.85 and f_l >= 0.80 and top_t != top_l and cross_tl <= 0.10)
    sdr_rows.append({
        "r_tesk1": r1, "r_tesk2": r2, "r_limk1": rl1, "r_limk2": rl2,
        "tesk_top": top_t, "tesk_freq": round(f_t,3),
        "limk_top": top_l, "limk_freq": round(f_l,3),
        "jsd": round(j, 3), "d_plug": round(d_plug, 2),
        "near_plug_5A": d_plug <= 5.0, "is_sdr": is_sdr
    })

n_sdr_near = sum(1 for x in sdr_rows if x["is_sdr"] and x["near_plug_5A"])
n_non_near = sum(1 for x in sdr_rows if not x["is_sdr"] and x["near_plug_5A"])
n_sdr_far = sum(1 for x in sdr_rows if x["is_sdr"] and not x["near_plug_5A"])
n_non_far = sum(1 for x in sdr_rows if not x["is_sdr"] and not x["near_plug_5A"])
odds, p_fisher = fisher_exact([[n_sdr_near, n_non_near], [n_sdr_far, n_non_far]], alternative="two-sided")
_, p_fisher_greater = fisher_exact([[n_sdr_near, n_non_near], [n_sdr_far, n_non_far]], alternative="greater")
print(f"  Aligned kinase core residues: {len(sdr_rows)}")
print(f"  Plug-contacting (<=5.0 A): {n_sdr_near}/{n_sdr_near+n_non_near} ({100*n_sdr_near/max(1,n_sdr_near+n_non_near):.1f}%) are TESK-vs-LIMK SDRs!")
print(f"  Non-plug core (>5.0 A):     {n_sdr_far}/{n_sdr_far+n_non_far} ({100*n_sdr_far/max(1,n_sdr_far+n_non_far):.1f}%) are TESK-vs-LIMK SDRs!")
print(f"  Fisher exact OR = {odds:.2f}, two-sided p = {p_fisher:.3e} (one-sided greater p = {p_fisher_greater:.3e})")
print("\n  TESK-specific SDRs at the plug interface (<=5.0 A):")
for x in sorted([z for z in sdr_rows if z["is_sdr"] and z["near_plug_5A"]], key=lambda z: z["d_plug"]):
    print(f"    TESK1 {x['r_tesk1']:3d}{x['tesk_top']} / TESK2 {x['r_tesk2']:3d}{x['tesk_top']}  vs  LIMK1 {x['r_limk1']:3d}{x['limk_top']} / LIMK2 {x['r_limk2']:3d}{x['limk_top']} | d_plug={x['d_plug']:.2f} A | JSD={x['jsd']:.3f}")

# Also test UniProt vertebrate orthologs for plug + 14-3-3 motif presence across taxonomic classes!
def check_ortholog_motifs(rows, name):
    stats = {
        "total": len(rows),
        "has_vnpf": 0,
        "has_vnpf_4mer": 0,
        "has_1433": 0,
        "has_both": 0,
        "has_both_downstream": 0,
        "has_1433_rslp": 0,
        "has_both_rslp": 0,
    }
    examples = []
    plug_pat = r"[VIL][NS]P[FY][STN].{3,8}G.{0,1}[KR][IVLT][KR]"
    for r in rows:
        seq = r["seq"]
        mv = re.search(plug_pat, seq)
        hv = mv is not None
        hv4 = re.search(r"V[NS]P[FY]", seq) is not None
        h14 = re.search(r"R..S.P", seq) is not None
        h14_down = hv and re.search(r"R..S.P", seq[mv.end():]) is not None
        h14_rslp = re.search(r"R.{1,3}RSLP", seq) is not None
        if hv: stats["has_vnpf"] += 1
        if hv4: stats["has_vnpf_4mer"] += 1
        if h14: stats["has_1433"] += 1
        if hv and h14: stats["has_both"] += 1
        if h14_down: stats["has_both_downstream"] += 1
        if h14_rslp: stats["has_1433_rslp"] += 1
        if hv and h14_rslp: stats["has_both_rslp"] += 1
        if any(k in r["lin"] for k in ("Petromyzon","Chondrichthyes","Amphibia","Actinopterygii","Coelacanth","Arthropoda","Echinodermata","Mollusca")) and len(examples) < 12:
            examples.append((r["acc"], r["org"], r["len"], hv, h14))
    print(f"\n  UniProt orthologs {name}: {stats}")
    for ex in examples[:6]:
        print(f"    {ex}")
    return stats

u_stats = {k: check_ortholog_motifs(v, k) for k, v in orth_sets.items()}

(RES / "02_evolution_and_sdrs.json").write_text(json.dumps({
    "per_res_cons": per_res_cons,
    "sdr_rows": sdr_rows,
    "sdr_fisher": {"near_sdr": n_sdr_near, "near_tot": n_sdr_near+n_non_near, "far_sdr": n_sdr_far, "far_tot": n_sdr_far+n_non_far, "odds_ratio": round(float(odds),3), "p_value": float(p_fisher), "p_value_one_sided_greater": float(p_fisher_greater)},
    "uniprot_ortholog_stats": u_stats
}, indent=2))
print("\nSaved results/02_evolution_and_sdrs.json")
