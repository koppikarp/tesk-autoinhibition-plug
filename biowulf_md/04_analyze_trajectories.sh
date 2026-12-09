#!/usr/bin/env bash
# Analyze all 18 Biowulf 250 ns production trajectories (cpptraj + MMPBSA.py + compact JSON/tarball).
set -euo pipefail

module load amber/26 2>/dev/null || module load amber

BASE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$BASE_DIR"

NCPU="${SLURM_NTASKS:-16}"

for VAR in T2_WT T2_NFR_AAA T2_F402A T2_A404V T1_WT T1_R384W; do
  SYS_DIR="${BASE_DIR}/systems/${VAR}"

  for REP in 1 2 3; do
    RUN_DIR="${BASE_DIR}/runs/${VAR}/rep${REP}"
    ANA_DIR="${BASE_DIR}/results/${VAR}/rep${REP}"
    mkdir -p "$ANA_DIR"

    if [[ ! -f "${RUN_DIR}/prod.nc" ]]; then
      echo "WARNING: Missing ${RUN_DIR}/prod.nc -- skipping ${VAR} rep${REP}"
      continue
    fi

    echo "=== Analyzing ${VAR} rep${REP} ==="

    if [[ "$VAR" == T2_* ]]; then
      ANCHOR_MASK=":1-265"
      FIT_MASK=":91-261@CA"
      PLUG_FIT_MASK=":268-286@CA"
      PLUG_RANGE=":266-289"
      NRES=289
      DIST_CMDS=$(cat <<DEOF
distance d_N400_D258 :269@CA :210@CA out ${ANA_DIR}/dist_N400_D258.dat
distance d_F402_P220 :271@CA :172@CA out ${ANA_DIR}/dist_F402_P220.dat
distance d_R405_L228 :274@CA :180@CA out ${ANA_DIR}/dist_R405_L228.dat
distance d_K414_D176 :283@NZ :128@OD2 out ${ANA_DIR}/dist_K414_D176.dat
distance d_plug_cleft_com :268-278@CA :172,180,210@CA out ${ANA_DIR}/dist_plug_cleft_com.dat
DEOF
)
    else
      ANCHOR_MASK=":1-263"
      FIT_MASK=":85-257@CA"
      PLUG_FIT_MASK=":266-284@CA"
      PLUG_RANGE=":264-287"
      NRES=287
      DIST_CMDS=$(cat <<DEOF
distance d_N379_D259 :267@CA :206@CA out ${ANA_DIR}/dist_N379_D259.dat
distance d_F381_P221 :269@CA :168@CA out ${ANA_DIR}/dist_F381_P221.dat
distance d_R384_L229 :272@CA :176@CA out ${ANA_DIR}/dist_R384_L229.dat
distance d_D396_K179 :284@OD1 :126@NZ out ${ANA_DIR}/dist_D396_K179.dat
distance d_plug_cleft_com :266-276@CA :168,176,206@CA out ${ANA_DIR}/dist_plug_cleft_com.dat
DEOF
)
    fi

    # Pass 1: Autoimage and strip solvent/ions
    cat > "${ANA_DIR}/cpptraj_strip.in" <<EOF
parm ${SYS_DIR}/solv.prmtop
trajin ${RUN_DIR}/prod.nc
autoimage anchor ${ANCHOR_MASK}
strip :WAT,Na+,Cl-
trajout ${ANA_DIR}/prod_dry.nc netcdf
run
clear trajin

trajin ${SYS_DIR}/solv.inpcrd
strip :WAT,Na+,Cl-
trajout ${ANA_DIR}/ref_dry.rst7 restart
run
quit
EOF
    cpptraj -i "${ANA_DIR}/cpptraj_strip.in" > "${ANA_DIR}/cpptraj_strip.log"

    # Pass 2: Geometry, RMSF, anchor distances, SASA, inter-chain H-bonds
    cat > "${ANA_DIR}/cpptraj.in" <<EOF
parm ${SYS_DIR}/complex.prmtop
trajin ${ANA_DIR}/prod_dry.nc
reference ${ANA_DIR}/ref_dry.rst7 [ref0]

rms core_rmsd ${FIT_MASK} ref [ref0] out ${ANA_DIR}/rmsd_core.dat
rms plug_rmsd ${PLUG_FIT_MASK} ref [ref0] nofit out ${ANA_DIR}/rmsd_plug.dat
atomicfluct rmsf_ca :1-${NRES}@CA byres start 1001 stop 5000 out ${ANA_DIR}/rmsf_ca.dat
${DIST_CMDS}
surf sasa_all :1-${NRES} out ${ANA_DIR}/sasa_total.dat
hbond hb_plug :1-${NRES} dist 3.5 angle 135 nointramol avgout ${ANA_DIR}/hbond_plug_avg.dat series uuseries ${ANA_DIR}/hbond_plug_series.dat
run
quit
EOF
    cpptraj -i "${ANA_DIR}/cpptraj.in" > "${ANA_DIR}/cpptraj.log"
    rm -f "${ANA_DIR}/ref_dry.rst7"

    # MM/GBSA (igb=8 GBn2, equilibrated 50-250 ns window)
    cd "$ANA_DIR"
    if command -v MMPBSA.py.MPI >/dev/null 2>&1 && command -v mpirun >/dev/null 2>&1; then
      mpirun -np "$NCPU" MMPBSA.py.MPI -O \
        -i "${BASE_DIR}/inputs/mmpbsa.in" \
        -cp "${SYS_DIR}/complex.prmtop" \
        -rp "${SYS_DIR}/receptor.prmtop" \
        -lp "${SYS_DIR}/ligand.prmtop" \
        -y "${ANA_DIR}/prod_dry.nc" \
        -o "${ANA_DIR}/mmpbsa_FINAL_RESULTS.dat" \
        -eo "${ANA_DIR}/mmpbsa_per_frame.csv" > "${ANA_DIR}/mmpbsa.log" 2>&1
    else
      MMPBSA.py -O \
        -i "${BASE_DIR}/inputs/mmpbsa.in" \
        -cp "${SYS_DIR}/complex.prmtop" \
        -rp "${SYS_DIR}/receptor.prmtop" \
        -lp "${SYS_DIR}/ligand.prmtop" \
        -y "${ANA_DIR}/prod_dry.nc" \
        -o "${ANA_DIR}/mmpbsa_FINAL_RESULTS.dat" \
        -eo "${ANA_DIR}/mmpbsa_per_frame.csv" > "${ANA_DIR}/mmpbsa.log" 2>&1
    fi
    cd "$BASE_DIR"
  done
done

python3 "${BASE_DIR}/aggregate_amber_results.py" --root "${BASE_DIR}"

tar -czf "${BASE_DIR}/tesk_biowulf_md_results.tar.gz" \
  --exclude="*.nc" --exclude="*.rst7" --exclude="_MMPBSA_*" \
  -C "${BASE_DIR}" results/

echo "=== Analysis complete ==="
echo "Provide back EITHER:"
echo "  1) ${BASE_DIR}/tesk_biowulf_md_results.tar.gz"
echo "  2) ${BASE_DIR}/results/tesk_biowulf_md_summary.json"
