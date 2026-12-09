#!/usr/bin/env bash
# Prepare AMBER ff14SB + TIP3P + 150 mM NaCl topologies for all 6 TESK2/TESK1 variants on Biowulf.
# Usage: bash 00_prep_systems.sh  (run inside an sinteractive session after `module load amber`)
set -euo pipefail

module load amber/26 2>/dev/null || module load amber

BASE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$BASE_DIR"

for VAR in T2_WT T2_NFR_AAA T2_F402A T2_A404V T1_WT T1_R384W; do
  SYS_DIR="${BASE_DIR}/systems/${VAR}"
  mkdir -p "$SYS_DIR"
  PDB="${BASE_DIR}/structures/tesk_${VAR}.pdb"
  if [[ "$VAR" == T2_* ]]; then
    PLUG_MASK=":266-289"
  else
    PLUG_MASK=":264-287"
  fi
  echo "=== Preparing ${VAR} from ${PDB} (ligand mask=${PLUG_MASK}) ==="

  # Pass 1: Solvate in truncated octahedron (12.0 A buffer) to determine exact water count
  cat > "${SYS_DIR}/leap_pass1.in" <<EOF
source leaprc.protein.ff14SB
source leaprc.water.tip3p
set default PBRadii mbondi3
mol = loadpdb ${PDB}
solvateoct mol TIP3PBOX 12.0
quit
EOF
  tleap -f "${SYS_DIR}/leap_pass1.in" > "${SYS_DIR}/leap_pass1.log"

  N_WAT=$(awk '/Added [0-9]+ residues/ {print $2; exit}' "${SYS_DIR}/leap_pass1.log")
  if [[ -z "$N_WAT" ]]; then
    echo "ERROR: Could not parse water count from ${SYS_DIR}/leap_pass1.log" >&2
    exit 1
  fi
  N_PAIRS=$(awk -v nw="$N_WAT" 'BEGIN{printf "%d", int(nw * 0.15 / 55.5 + 0.5)}')
  echo "  ${VAR}: ${N_WAT} TIP3P waters -> adding neutralizing ions + ${N_PAIRS} Na+/Cl- pairs (~150 mM)"

  # Pass 2: Build neutralized + 150 mM NaCl solvated topology and coordinates
  cat > "${SYS_DIR}/leap_pass2.in" <<EOF
source leaprc.protein.ff14SB
source leaprc.water.tip3p
set default PBRadii mbondi3
mol = loadpdb ${PDB}
solvateoct mol TIP3PBOX 12.0
addionsrand mol Na+ 0
addionsrand mol Cl- 0
addionsrand mol Na+ ${N_PAIRS} Cl- ${N_PAIRS}
saveamberparm mol ${SYS_DIR}/solv.prmtop ${SYS_DIR}/solv.inpcrd
savepdb mol ${SYS_DIR}/solv_init.pdb
quit
EOF
  tleap -f "${SYS_DIR}/leap_pass2.in" > "${SYS_DIR}/leap_pass2.log"

  # Build exact dry MM/GBSA topologies directly from solv.prmtop via ante-MMPBSA.py
  ante-MMPBSA.py \
    -p "${SYS_DIR}/solv.prmtop" \
    -c "${SYS_DIR}/complex.prmtop" \
    -r "${SYS_DIR}/receptor.prmtop" \
    -l "${SYS_DIR}/ligand.prmtop" \
    -s ":WAT,Na+,Cl-" \
    -n "${PLUG_MASK}" \
    --radii mbondi3 > "${SYS_DIR}/ante_mmpbsa.log"

  rm -f leap.log
  echo "  ${VAR} ready: solv.prmtop, solv.inpcrd, complex.prmtop, receptor.prmtop, ligand.prmtop"
done

echo "All 6 AMBER systems prepared successfully under ${BASE_DIR}/systems/"
