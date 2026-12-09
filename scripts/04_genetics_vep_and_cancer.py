#!/usr/bin/env python3
"""Step 4: Confounder-Controlled Human Genetics (gnomAD v4 + full VEP REVEL/CADD sweep),
cBioPortal Pan-Cancer Somatic Mutation Audit, GTEx v2 54-Tissue Co-Expression, and HPA Localization."""
import json, math, re, urllib.parse, urllib.request
from pathlib import Path
import numpy as np
from scipy.stats import fisher_exact, mannwhitneyu

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
TD = DATA / "triage_tesk"
VAL_DIR = DATA / "triage_tesk_val"
RES = ROOT / "results"

def fetch(url, p=None, data=None, headers=None, timeout=60):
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
            import time; time.sleep(1.5)

# 1. gnomAD v4 Confounder-Controlled Constraint (TESK1, TESK2, plus LIMK1, LIMK2 paralog controls)
print("=== 1. gnomAD v4 CONFOUNDER-CONTROLLED CONSTRAINT (TESK1/2 vs LIMK1/2) ===", flush=True)
gn_out = {}
TRANS = {("C","T"),("T","C"),("G","A"),("A","G")}

for gene, acc, regions in [
    ("TESK1", "Q15569", [("Core",55,315),("Linker",320,375),("Plug",378,396),("Spacer",397,432),("Site1433",433,445),("ProTail",446,626)]),
    ("TESK2", "Q96S53", [("Core",49,309),("Linker",315,396),("Plug",399,417),("Spacer",418,451),("Site1433",452,464),("ProTail",465,571)]),
    ("LIMK1", "P53667", [("LIM_PDZ",25,258),("Linker",259,335),("Core",339,604),("Tail",605,647)]),
    ("LIMK2", "P53671", [("LIM_PDZ",12,239),("Linker",240,325),("Core",331,608),("Tail",609,638)]),
]:
    gp = VAL_DIR / f"gnomad_{gene}.json"
    if not gp.exists(): gp = DATA / f"gnomad_{gene}.json"
    gql = f"""query G {{ gene(gene_symbol: "{gene}", reference_genome: GRCh38) {{
      gnomad_constraint {{ mis_z pLI lof_z oe_mis oe_lof }}
      variants(dataset: gnomad_r4) {{ variant_id pos ref alt hgvsp consequence exome {{ ac }} genome {{ ac }} }}
    }} }}"""
    gd = json.loads(fetch("https://gnomad.broadinstitute.org/api", gp, data=json.dumps({"query": gql}).encode(), headers={"Content-Type":"application/json"}))["data"]["gene"]
    mis_n, syn_n, ac_res, tv_mis, tv_syn = {}, {}, {}, {}, {}
    for v in gd["variants"]:
        m = re.search(r"p\.[A-Za-z]+(\d+)", v.get("hgvsp") or "")
        if not m: continue
        pos = int(m.group(1))
        ac = ((v.get("exome") or {}).get("ac") or 0) + ((v.get("genome") or {}).get("ac") or 0)
        if ac == 0: continue
        tv = (v.get("ref"), v.get("alt")) not in TRANS
        csq = v.get("consequence") or ""
        if "missense" in csq:
            mis_n[pos] = mis_n.get(pos, 0) + 1
            ac_res[pos] = ac_res.get(pos, 0) + ac
            if tv: tv_mis[pos] = tv_mis.get(pos, 0) + 1
        elif "synonymous" in csq:
            syn_n[pos] = syn_n.get(pos, 0) + 1
            if tv: tv_syn[pos] = tv_syn.get(pos, 0) + 1
    reg_res = {}
    print(f"\n{gene} constraint: {gd.get('gnomad_constraint')}")
    for rname, s, e in regions:
        L = e - s + 1
        acs = [ac_res.get(r, 0) for r in range(s, e+1)]
        zm = sum(1 for a in acs if a == 0)
        nm = sum(mis_n.get(r, 0) for r in range(s, e+1))
        ns = sum(syn_n.get(r, 0) for r in range(s, e+1))
        tvm = sum(tv_mis.get(r, 0) for r in range(s, e+1))
        tvs = sum(tv_syn.get(r, 0) for r in range(s, e+1))
        reg_res[rname] = {
            "span": [s, e], "L": L, "mis": nm, "syn": ns,
            "mis_syn": round(nm/max(1,ns), 2), "tv_mis_syn": round(tvm/max(1,tvs), 2),
            "zero_mis_cnt": zm, "zero_mis_frac": round(zm/L, 3),
            "sum_ac": sum(acs), "mean_ac": round(float(np.mean(acs)), 2), "median_ac": round(float(np.median(acs)), 1),
            "acs_per_res": acs
        }
        print(f"  {rname:10s} ({s:3d}-{e:3d}): Mis/Syn={nm:3d}/{ns:3d} ({reg_res[rname]['mis_syn']:.2f}) Tv={tvm}/{tvs} ({reg_res[rname]['tv_mis_syn']:.2f}) | 0-mis={zm}/{L} ({reg_res[rname]['zero_mis_frac']:.3f}) | mean_AC={reg_res[rname]['mean_ac']:5.1f} med={reg_res[rname]['median_ac']:4.1f}")
    if gene in ("TESK1", "TESK2"):
        p_acs = reg_res["Plug"]["acs_per_res"]
        l_acs = reg_res["Linker"]["acs_per_res"]
        t_acs = reg_res["ProTail"]["acs_per_res"]
        _, p_mw_link = mannwhitneyu(p_acs, l_acs, alternative="two-sided")
        _, p_mw_tail = mannwhitneyu(p_acs, t_acs, alternative="two-sided")
        _, p_zm_link = fisher_exact([[reg_res["Plug"]["zero_mis_cnt"], reg_res["Plug"]["L"]-reg_res["Plug"]["zero_mis_cnt"]],
                                     [reg_res["Linker"]["zero_mis_cnt"], reg_res["Linker"]["L"]-reg_res["Linker"]["zero_mis_cnt"]]], alternative="two-sided")
        reg_res["stats_vs_controls"] = {"mw_plug_vs_linker_p": float(p_mw_link), "mw_plug_vs_protail_p": float(p_mw_tail), "fisher_0mis_vs_linker_p": float(p_zm_link)}
        print(f"  -> Plug vs Linker: MW-U AC p={p_mw_link:.2e}, 0-mis Fisher p={p_zm_link:.2e} | Plug vs ProTail MW-U p={p_mw_tail:.2e}")
    gn_out[gene] = {"constraint": gd.get("gnomad_constraint"), "regions": reg_res}

# 2. Full Ensembl VEP Sweep across TESK1 (320-450) and TESK2 (320-470)
print("\n=== 2. FULL ENSEMBL VEP SWEEP (REVEL, CADD, SIFT, POLYPHEN) ===", flush=True)
vep_summary = {}
for gene, lo, hi, p_lo, p_hi in [("TESK1", 320, 450, 378, 396), ("TESK2", 320, 470, 399, 417)]:
    gp = VAL_DIR / f"gnomad_{gene}.json"
    gd = json.loads(gp.read_text())["data"]["gene"]
    v_inputs = []
    v_meta = {}
    for v in gd["variants"]:
        m = re.search(r"p\.([A-Za-z]+)(\d+)([A-Za-z]+)", v.get("hgvsp") or "")
        if not m or "missense" not in (v.get("consequence") or ""): continue
        pos = int(m.group(2))
        if not (lo <= pos <= hi): continue
        ac = ((v.get("exome") or {}).get("ac") or 0) + ((v.get("genome") or {}).get("ac") or 0)
        if ac == 0: continue
        chrom, p_nt, ref, alt = v["variant_id"].split("-")
        v_inputs.append(f"{chrom} {p_nt} . {ref} {alt} . . .")
        v_meta[f"{p_nt}:{ref}>{alt}"] = (pos, v["hgvsp"], ac)
    # Batch in chunks of 180
    vep_cache = DATA / f"vep_sweep_{gene}.json"
    if not vep_cache.exists():
        all_rows = []
        for k in range(0, len(v_inputs), 180):
            chunk = v_inputs[k:k+180]
            txt = fetch("https://rest.ensembl.org/vep/human/region?CADD=1&REVEL=1", data=json.dumps({"variants": chunk}).encode(), headers={"Content-Type":"application/json","Accept":"application/json"})
            all_rows.extend(json.loads(txt))
        vep_cache.write_text(json.dumps(all_rows))
    vep_rows = json.loads(vep_cache.read_text())
    pts = []
    for row in vep_rows:
        pos_nt = str(row.get("start"))
        als = row.get("allele_string", "").split("/")
        key = f"{pos_nt}:{als[0]}>{als[1]}" if len(als) == 2 else None
        meta = v_meta.get(key)
        if not meta: continue
        tcs = [t for t in row.get("transcript_consequences", []) if t.get("gene_symbol") == gene]
        if not tcs: continue
        t = tcs[0]
        pts.append({"pos": meta[0], "hgvsp": meta[1], "ac": meta[2], "revel": t.get("revel"), "cadd": t.get("cadd_phred"), "sift": t.get("sift_score"), "polyphen": t.get("polyphen_score")})
    plug_rev = [x["revel"] for x in pts if p_lo <= x["pos"] <= p_hi and x["revel"] is not None]
    flank_rev = [x["revel"] for x in pts if not (p_lo <= x["pos"] <= p_hi) and x["pos"] < (433 if gene=="TESK1" else 452) and x["revel"] is not None]
    plug_cadd = [x["cadd"] for x in pts if p_lo <= x["pos"] <= p_hi and x["cadd"] is not None]
    flank_cadd = [x["cadd"] for x in pts if not (p_lo <= x["pos"] <= p_hi) and x["pos"] < (433 if gene=="TESK1" else 452) and x["cadd"] is not None]
    _, p_rev = mannwhitneyu(plug_rev, flank_rev, alternative="two-sided") if plug_rev and flank_rev else (0, 1.0)
    _, p_cadd = mannwhitneyu(plug_cadd, flank_cadd, alternative="two-sided") if plug_cadd and flank_cadd else (0, 1.0)
    print(f"  {gene}: plug REVEL mean={np.mean(plug_rev):.3f} vs flank {np.mean(flank_rev):.3f} (p={p_rev:.2e}) | plug CADD mean={np.mean(plug_cadd):.1f} vs flank {np.mean(flank_cadd):.1f} (p={p_cadd:.2e})")
    vep_summary[gene] = {"points": pts, "plug_revel_mean": round(float(np.mean(plug_rev)),3), "flank_revel_mean": round(float(np.mean(flank_rev)),3), "p_revel": float(p_rev), "plug_cadd_mean": round(float(np.mean(plug_cadd)),2), "flank_cadd_mean": round(float(np.mean(flank_cadd)),2), "p_cadd": float(p_cadd)}

# 3. Pan-Cancer Somatic Mutation Audit via cBioPortal (TCGA PanCancer Atlas)
print("\n=== 3. cBIOPORTAL PAN-CANCER SOMATIC MUTATIONS (TESK1 & TESK2) ===", flush=True)
cbio_res = {}
try:
    # Query Entrez gene IDs for TESK1 (7016) and TESK2 (10420) across all TCGA PanCan Atlas studies!
    studies = json.loads(fetch("https://www.cbioportal.org/api/studies?keyword=tcga_pan_can_atlas_2018", DATA / "cbio_studies.json"))
    tcga_profs = [f"{s['studyId']}_mutations" for s in studies if "tcga_pan_can_atlas_2018" in s["studyId"]]
    print(f"  Querying {len(tcga_profs)} TCGA PanCan Atlas 2018 mutation profiles...", flush=True)
    for gene, egid, core_end, p_lo, p_hi in [("TESK1", 7016, 314, 378, 396), ("TESK2", 10420, 313, 399, 417)]:
        mut_p = DATA / f"cbio_{gene}.json"
        if not mut_p.exists():
            payload = {"entrezGeneIds": [egid], "molecularProfileIds": tcga_profs}
            txt = fetch("https://www.cbioportal.org/api/mutations/fetch", mut_p, data=json.dumps(payload).encode(), headers={"Content-Type":"application/json","Accept":"application/json"})
        muts = json.loads(mut_p.read_text())
        plug_muts, trunc_315_445, all_muts = [], [], []
        for m in muts:
            pc = m.get("proteinChange", "")
            mt = m.get("mutationType", "")
            mm = re.search(r"(\d+)", pc)
            pos = int(mm.group(1)) if mm else None
            all_muts.append((pos, pc, mt, m.get("studyId")))
            if pos and p_lo <= pos <= p_hi:
                plug_muts.append((pos, pc, mt, m.get("studyId")))
            if pos and core_end < pos <= p_hi + 30 and any(k in mt.lower() for k in ("nonsense","frame","splice")):
                trunc_315_445.append((pos, pc, mt, m.get("studyId")))
        print(f"  {gene} TCGA somatic muts={len(all_muts)} | in plug({p_lo}-{p_hi})={len(plug_muts)}: {plug_muts[:8]} | C-term truncations removing plug({core_end}-{p_hi+30})={len(trunc_315_445)}: {trunc_315_445[:8]}")
        cbio_res[gene] = {"total": len(all_muts), "plug_muts": plug_muts, "truncations_removing_plug": trunc_315_445}
except Exception as ex:
    print("  cBioPortal err:", ex)

# 4. Expanded GTEx 54-tissue co-expression + HPA subcellular localization
print("\n=== 4. GTEx 54-TISSUE MATRIX & HUMAN PROTEIN ATLAS ===", flush=True)
gtex_genes = ["TESK1", "TESK2", "CFL1", "CFL2", "YWHAB", "YWHAE", "YWHAG", "SPRED1", "PARVA", "LIMK1", "LIMK2"]
gtex_mat = {}
for g in gtex_genes:
    p_old = VAL_DIR / f"gtex_med_{g}.json"
    p_new = DATA / f"gtex_med_{g}.json"
    if p_old.exists() and not p_new.exists(): p_new.write_text(p_old.read_text())
    if not p_new.exists():
        d = json.loads(fetch(f"https://rest.ensembl.org/xrefs/symbol/homo_sapiens/{g}?content-type=application/json"))
        ens = next((x["id"] for x in d if x.get("type")=="gene" and x.get("id","").startswith("ENSG")), None)
        ref = json.loads(fetch(f"https://gtexportal.org/api/v2/reference/gene?geneId={ens}&format=json"))
        gid = ref["data"][0]["gencodeId"]
        fetch(f"https://gtexportal.org/api/v2/expression/medianGeneExpression?gencodeId={gid}&datasetId=gtex_v8&format=json", p_new)
    med = json.loads(p_new.read_text())
    gtex_mat[g] = {r["tissueSiteDetailId"]: r["median"] for r in med.get("data", [])}

tissues = sorted(gtex_mat["TESK1"].keys())
corr_out = {}
for base in ("TESK1", "TESK2"):
    v1 = np.array([math.log2(1 + gtex_mat[base][t]) for t in tissues])
    corr_out[base] = {g: round(float(np.corrcoef(v1, [math.log2(1 + gtex_mat[g][t]) for t in tissues])[0,1]), 3) for g in gtex_genes if g != base}
    print(f"  GTEx r({base}): {corr_out[base]}")

hpa_out = {}
for g, ens in [("TESK1","ENSG00000107140"), ("TESK2","ENSG00000070759")]:
    try:
        hpa = json.loads(fetch(f"https://www.proteinatlas.org/{ens}.json", DATA / f"hpa_{g}.json"))
        hpa_out[g] = {"subcellular_main": hpa.get("Subcellular main location"), "subcellular_add": hpa.get("Subcellular additional location"), "rna_specificity": hpa.get("RNA tissue specificity")}
        print(f"  HPA {g}: {hpa_out[g]}")
    except Exception as ex:
        print(f"  HPA {g} err:", ex)

(RES / "04_genetics_vep_cancer_gtex.json").write_text(json.dumps({
    "gnomad": gn_out, "vep": vep_summary, "cbio": cbio_res, "gtex_corr": corr_out, "hpa": hpa_out
}, indent=2))
print("\nSaved results/04_genetics_vep_cancer_gtex.json")
