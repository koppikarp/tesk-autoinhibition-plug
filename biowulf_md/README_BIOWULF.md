# TESK1/TESK2 Explicit-Solvent AMBER GPU MD on NIH Biowulf (4.5 us Total)

This directory contains everything required to run **250 ns x 3 independent replicates** across six TESK2 and TESK1 autoinhibitory plug systems (**4.5 us total**) on NIH Biowulf using `pmemd.cuda` (AMBER `ff14SB` + `TIP3P` + 150 mM NaCl, `310 K`, `1 bar`):

- **TESK2 (Chain A 49–313, Chain B 397–420; 289 aa):**
  1. `T2_WT` (wild-type baseline)
  2. `T2_NFR_AAA` (`N400A/F402A/R405A` primary cleft-release perturbation)
  3. `T2_F402A` (single hydrophobic cleft anchor)
  4. `T2_A404V` (`gnomAD AC=10` benign population negative control)
- **TESK1 (Chain A 54–316, Chain B 376–399; 287 aa):**
  5. `T1_WT` (paralog wild-type baseline)
  6. `T1_R384W` (recurrent TCGA somatic cancer hotspot in `STAD`/`UCEC`)

All six starting PDBs (`structures/tesk_*.pdb`) are built deterministically from wild-type AFDB coordinates (`AF-Q96S53.pdb`, `AF-Q15569.pdb`) with zero AlphaFold 3 mutant bias.

## 1. Upload to Biowulf `/data/$USER`
Do **not** run AMBER MD inside `/home` (quota is small):

```bash
scp -r /Users/pratik/Development/Sequencing/tesk-autoinhibition-plug/biowulf_md $USER@biowulf.nih.gov:/data/$USER/tesk_md
ssh $USER@biowulf.nih.gov
cd /data/$USER/tesk_md
```

## 2. Check Available GPUs
```bash
freen
```
Check free counts for `a100`, `l40s`, or `v100x` in the `gpu` partition. `run_biowulf_array.sbatch` defaults to `gpu:a100:1`; swap to `l40s` or `v100x` if A100s are queued.

## 3. Build AMBER Topologies (Interactive CPU Session)
```bash
sinteractive --cpus-per-task=4 --mem=16g --time=01:00:00
module load amber/26   # or: module load amber
bash 00_prep_systems.sh
exit
```

## 4. Submit All 18 Production Runs (250 ns x 3 Replicates x 6 Variants)
```bash
mkdir -p logs
sbatch run_biowulf_array.sbatch
squeue -u $USER
```

## 5. Analyze Trajectories and Package Compact Results
Once all 18 array tasks complete:

```bash
sbatch analyze_biowulf.sbatch
```

When `analyze_biowulf.sbatch` finishes, download the compact results tarball (excludes multi-GB `.nc` trajectories) back to your Mac and share it to populate the preprint:

```bash
scp $USER@biowulf.nih.gov:/data/$USER/tesk_md/tesk_biowulf_md_results.tar.gz .
```
