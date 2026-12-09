# Human *TESK1* and *TESK2* C-Terminal Pseudosubstrate Autoinhibitory Plug

Self-contained code, metazoan ortholog alignments, AlphaFold DB / PDB / zero-MSA ESMFold structural models, OpenMM MM-GBSA energetics, 4.5 µs explicit-solvent AMBER Biowulf GPU MD summary datasets and scripts, gnomAD v4 / Ensembl VEP / TCGA / GTEx datasets, editable Fignimble vector figures, Twitter explainer assets, and compiled preprint for:

> **A Conserved >550-Myr C-Terminal Pseudosubstrate Plug Autoinhibits Human *TESK1* and *TESK2* Upstream of the 14-3-3$\beta$ Switch**  
> Pratik Koppikar (University of Cambridge)

---

## Summary of Key Findings

1. **>550-Myr chordate pseudosubstrate plug predating 14-3-3$\beta$:** Across `2,924` UniProt metazoan homologs, *TESK1* (`378–396`) and *TESK2* (`399–417`) share an unannotated 19-residue motif (`VNPFSxR[E/Q]DLxGGKIK[FF/LL]D`) positioned roughly 40 residues upstream of the inhibitory 14-3-3$\beta$ phosphorylation site (`Ser437`/`Ser456`). This element originated in the chordate stem lineage prior to cephalochordate divergence (*Branchiostoma* `A0A8J9YXQ4`, >550 Myr) before 14-3-3$\beta$ capture and is absent from all `1,664` examined *LIMK1*/*LIMK2* and `67` non-chordate invertebrate *TESK* sequences.
2. **Direct occlusion of the cofilin-1 substrate cleft & zero-MSA ESMFold validation:** Independent paralog models align the core plug inside the kinase substrate cradle at `0.65 Å` rigid C-lobe RMSD, burying `831.8–900.4 Å²` and sterically occluding `31` residues of phosphorylated cofilin-1 from the experimental *LIMK1*–cofilin-1 co-crystal structure (`5HVK`, including phospho-Ser3 `SEP3` at `0.67 Å`, minimal heavy-atom distance `0.36 Å`). Zero-MSA **ESMFold** independently docks wild-type human and frog *TESK2* (`7.09 Å` and `6.41 Å`), releases upon `N400A/F402A/R405A` mutation (`12.51 Å`), and fails on a `LIMK1`-core + `TESK2`-plug chimera (`19.93 Å`).
3. **4.5 µs explicit-solvent AMBER GPU MD resolves bipartite autoinhibition & paralog divergence:** Across `18 × 250 ns` NPT trajectories (`ff14SB + TIP3P`, `310 K`, `0.15 M NaCl`, `50–250 ns` equilibrated window), `TESK2 WT` (`2.96 ± 0.27 Å`, `92.9%` bound `<4.0 Å`) and benign control `TESK2 A404V` (`gnomAD AC=10`, `2.47 ± 0.25 Å`, `99.6%` bound) stay tightly locked, single-anchor `F402A` shows cooperative bistability (`68.8%` bound), and triple-alanine `N400A/F402A/R405A` releases progressively (`5.44 ± 0.86 Å`, `11.5%` bound, Welch `p = 3.18e-4` vs WT; `p = 4.70e-4` vs pooled controls). By contrast, replacing the `GGKIKFFD` cap with `GGKIKLLD` in isolated `TESK1 WT` increases C-half mobility (`3.40 ± 1.45 Å` vs `1.04 ± 0.05 Å` RMSF; `0.8%` `<4.0 Å`, Welch `p = 0.0221`), explaining *TESK1*'s greater reliance on downstream 14-3-3$\beta$ clamping (`R384W` alone does not release isolated `TESK1`, `p = 0.111`).
4. **Human purifying selection & TCGA somatic truncations:** In gnomAD v4, both plugs show regional missense depletion relative to flanking linkers (`TESK1` `3.79` vs `28.07 AC/res`, two-sided `p = 1.50e-2`; `TESK2` `2.95` vs `42.43 AC/res`, two-sided `p = 9.50e-3`), steep spikes in non-AlphaFold Ensembl VEP `REVEL`/`CADD` pathogenicity (two-sided `p = 6.97e-8` to `2.64e-4`), and TCGA tumor mutations targeting plug anchors (`R384W`, `R405H`, `G411S`) alongside plug-excising truncations (`N370Tfs*6`, `R377*`, `H353Tfs*28`, `K412Qfs*6`) and downstream 14-3-3-deleting `G436*`.

---

## Repository Layout

```text
tesk-autoinhibition-plug/
├── preprint/
│   ├── tesk_autoinhibition_preprint.tex      # Preprint LaTeX manuscript (pure black Helvetica/Menlo)
│   ├── tesk_autoinhibition_preprint.pdf      # Compiled vector preprint PDF
│   ├── tesk_autoinhibition_supplement.tex    # Supplementary Information LaTeX source
│   ├── tesk_autoinhibition_supplement.pdf    # Compiled Supplementary Information PDF (Tables S1-S6c)
│   └── figures/                              # Fignimble vector figures & Twitter generator scripts
│       ├── style.py                          # Okabe-Ito + Deep Red styling & relative paths
│       ├── fig1.py ... fig5.py               # Main Figures 1-5 (177.8 mm double-column layout)
│       ├── panels/                           # Modular Matplotlib panels
│       ├── rendered/                         # Exported vector PDFs
│       ├── build_all.sh                      # Preflight checks + PDF/PNG figure export
│       ├── make_twitter_gif.py               # Animated opening GIF generator
│       └── make_twitter_figures.py           # Simplified Twitter PNG figure generator
├── twitter/                                  # Opening GIF, simplified Twitter figures, and thread text
├── scripts/                                  # Reproducible analysis scripts (01-07)
├── results/                                  # Verified JSON outputs (01-06, including 4.5 us MD summary)
├── data/                                     # Cached UniProt, AFDB, PDB, ESMFold, gnomAD, VEP, TCGA, GTEx data
├── af3_inputs/                               # AlphaFold 3 Server JSON job inputs
├── biowulf_md/                               # NIH Biowulf AMBER 4.5 us GPU MD prep, sbatch, and analysis scripts
├── DEEP_DIVE_REPORT.md                       # Detailed technical validation report
├── CITATION.cff
└── LICENSE
```

*(Note: The 8.7 GB raw explicit-solvent Biowulf trajectory archive `biowulf_md/tesk_biowulf_md_results.tar` is excluded from Git tracking via `.gitignore`; its full parsed replicate summary, RMSD traces, MM/GBSA decompositions, and Welch tests are committed in `results/06_biowulf_md_analysis.json`.)*

---

## Reproducing Figures and the Preprint

### 1. Re-render all main vector figures with Fignimble

```bash
uv tool install "git+https://github.com/pachterlab/Fignimble.git"
bash preprint/figures/build_all.sh
```

### 2. Compile the preprint and supplement PDFs

```bash
cd preprint
tectonic tesk_autoinhibition_preprint.tex
tectonic tesk_autoinhibition_supplement.tex
```

---

## License and Data Provenance

- Code, figures, and manuscript text: **MIT License** (`LICENSE`).
- Upstream public reference databases and tools: AlphaFold Protein Structure Database v6 (`CC-BY-4.0`), ESMFold / ESM Atlas, RCSB PDB (`5HVK`, `3S95`, `4TPT`, `5NXC`), OpenMM 8 & AMBER `ff14SB`, UniProtKB (`CC-BY-4.0`), InterPro, CATH-TED, Ensembl REST / VEP (`REVEL`, `CADD`), gnomAD v4 (`CC0`), cBioPortal TCGA PanCan Atlas 2018, GTEx v8, and Human Protein Atlas.
