#!/usr/bin/env python3
"""Step 1: Ground foundational TESK1/TESK2 literature (Toshima et al. 2001, Spred1, PARVA, etc.),
exact human vs rat/mouse numbering, UniProt PTMs/mutagenesis, and Ensembl splice isoforms."""
import json, urllib.parse, urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
TD = DATA / "triage_tesk"
RES = ROOT / "results"

def fetch(url, p=None):
    if p and p.exists(): return p.read_text()
    req = urllib.request.Request(url, headers={"User-Agent": "AntigravityResearch/1.0", "Accept": "application/json"})
    txt = urllib.request.urlopen(req, timeout=45).read().decode("utf-8", errors="replace")
    if p: p.write_text(txt)
    return txt

# 1. Fetch EuropePMC core records for Toshima & foundational TESK1/TESK2 papers
queries = [
    ("toshima_tesk1_1433", "EXT_ID:11555644"),
    ("toshima_tesk2", '"Toshima" "TESK2"'),
    ("tesk1_spred_spry", '"TESK1" ("Spred" OR "Sprouty" OR "parvin")'),
    ("tesk1_reviews", '"TESK1" "TESK2" "cofilin" review'),
]
lit_records = {}
for key, q in queries:
    url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/search?query={urllib.parse.quote(q)}&format=json&resultType=core&pageSize=6"
    d = json.loads(fetch(url, DATA / f"epmc_{key}.json"))
    recs = []
    for r in d.get("resultList", {}).get("result", []):
        recs.append({
            "pmid": r.get("pmid"),
            "pmcid": r.get("pmcid"),
            "doi": r.get("doi"),
            "year": r.get("pubYear"),
            "journal": r.get("journalTitle"),
            "title": r.get("title"),
            "abstract": r.get("abstractText", ""),
        })
    lit_records[key] = recs
    print(f"\n=== EPMC {key} ({len(recs)} hits) ===")
    for r in recs[:3]:
        print(f"  [{r['year']}] PMID:{r['pmid']} {r['journal']} | {r['title']}")
        print(f"    Abs: {r['abstract'][:350]}...")

# 2. Fetch rat & mouse TESK1/TESK2 UniProt to confirm exact Ser439 (rat) vs Ser437 (human) numbering!
up_map = {}
for label, acc in [
    ("HUMAN_TESK1", "Q15569"),
    ("RAT_TESK1", "Q63572"),
    ("MOUSE_TESK1", "O70146"),
    ("HUMAN_TESK2", "Q96S53"),
    ("MOUSE_TESK2", "Q8VCT9"),
    ("RAT_TESK2", "Q924U5"),
]:
    cached = TD / f"{acc}_uniprot.json"
    txt = cached.read_text() if cached.exists() else fetch(f"https://rest.uniprot.org/uniprotkb/{acc}.json", DATA / f"{acc}_uniprot.json")
    up = json.loads(txt)
    seq = up["sequence"]["value"]
    idx_vnp = seq.find("VNPF")
    idx_1433 = seq.find("RSLPS")
    if idx_1433 < 0: idx_1433 = seq.find("RSLPG")
    mods = [(f["location"]["start"].get("value"), f.get("description","")) for f in up.get("features",[]) if f["type"] in {"Modified residue","Mutagenesis","Region"}]
    up_map[label] = {
        "acc": acc, "len": len(seq),
        "vnpf_pos": idx_vnp + 1 if idx_vnp >= 0 else None,
        "plug_seq": seq[idx_vnp:idx_vnp+22] if idx_vnp >= 0 else None,
        "1433_ser_pos": idx_1433 + 2 if idx_1433 >= 0 else None,
        "1433_motif": seq[max(0,idx_1433-4):idx_1433+9] if idx_1433 >= 0 else None,
        "ptms_gt350": [m for m in mods if m[0] and m[0] >= 350]
    }
    print(f"\n{label:12s} ({acc}, {len(seq)}aa): VNPF@{up_map[label]['vnpf_pos']}={up_map[label]['plug_seq']} | 14-3-3_Ser@{up_map[label]['1433_ser_pos']} ({up_map[label]['1433_motif']})")
    for m in up_map[label]["ptms_gt350"]:
        print(f"  pos {m[0]}: {m[1]}")

# 3. Check Ensembl splice isoforms of human TESK1 (ENSG00000107140) and TESK2 (ENSG00000070759)
isoforms = {}
for gene, ens in [("TESK1", "ENSG00000107140"), ("TESK2", "ENSG00000070759")]:
    d = json.loads(fetch(f"https://rest.ensembl.org/lookup/id/{ens}?expand=1", DATA / f"ens_{gene}.json"))
    txs = []
    for t in d.get("Transcript", []):
        if t.get("biotype") != "protein_coding": continue
        tr = t.get("Translation") or {}
        txs.append({"id": t.get("id"), "len_aa": tr.get("length"), "is_canonical": t.get("is_canonical")})
    isoforms[gene] = txs
    print(f"\nEnsembl protein-coding isoforms for {gene}: {txs}")

# Check PhosphoSitePlus/UniProt phosphosite numbering in human TESK1 & TESK2 (check 378-460)
# Note: also check if any isoform in Ensembl/UniProt skips the plug exon!
for label in ("HUMAN_TESK1", "HUMAN_TESK2"):
    acc = up_map[label]["acc"]
    cached = TD / f"{acc}_uniprot.json"
    up = json.loads(cached.read_text())
    alt_seqs = [f for f in up.get("features", []) if f["type"] == "Alternative sequence"]
    print(f"\nUniProt alternative sequences for {label}:", [(a["location"]["start"].get("value"), a["location"]["end"].get("value"), a.get("description","")) for a in alt_seqs])

(RES / "01_biochem_ptm_isoforms.json").write_text(json.dumps({
    "literature": lit_records,
    "ortholog_numbering": up_map,
    "ensembl_isoforms": isoforms
}, indent=2))
print("\nSaved results/01_biochem_ptm_isoforms.json")
