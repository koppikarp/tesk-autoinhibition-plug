#!/usr/bin/env python3
"""Generate clean two-chain starting PDBs for Biowulf AMBER MD from WT AFDB structures.

All 6 systems are initialized strictly from wild-type AFDB structures (AF-Q96S53.pdb
for TESK2; AF-Q15569.pdb for TESK1) with zero AlphaFold 3 mutant coordinate bias.
Side-chain atoms past CB are stripped at mutated positions so tleap rebuilds cleanly.

Residue mapping:
  TESK2 (T2_WT, T2_NFR_AAA, T2_F402A, T2_A404V):
    Chain A: human 49-313  -> AMBER :1-265
      D176 -> :128, P220 -> :172, F221 -> :173, L228 -> :180, D258 -> :210
    Chain B: human 397-420 -> AMBER :266-289
      N400 -> :269, F402 -> :271, A404 -> :273, R405 -> :274, K414 -> :283
  TESK1 (T1_WT, T1_R384W):
    Chain A: human 54-316  -> AMBER :1-263
      K179 -> :126, P221 -> :168, L229 -> :176, D259 -> :206
    Chain B: human 376-399 -> AMBER :264-287
      N379 -> :267, F381 -> :269, R384 -> :272, D396 -> :284
"""
from pathlib import Path

TD = Path(__file__).resolve().parents[1] / "data" / "triage_tesk"
OUT_DIR = Path(__file__).resolve().parent / "structures"
OUT_DIR.mkdir(parents=True, exist_ok=True)

BACKBONE_PLUS_CB = {"N", "CA", "C", "O", "CB"}

SPECS = {
    "T2_WT":       (TD / "AF-Q96S53.pdb", (49, 313), (397, 420), {}),
    "T2_NFR_AAA":  (TD / "AF-Q96S53.pdb", (49, 313), (397, 420), {400: "ALA", 402: "ALA", 405: "ALA"}),
    "T2_F402A":    (TD / "AF-Q96S53.pdb", (49, 313), (397, 420), {402: "ALA"}),
    "T2_A404V":    (TD / "AF-Q96S53.pdb", (49, 313), (397, 420), {404: "VAL"}),
    "T1_WT":       (TD / "AF-Q15569.pdb", (54, 316), (376, 399), {}),
    "T1_R384W":    (TD / "AF-Q15569.pdb", (54, 316), (376, 399), {384: "TRP"}),
}


def build_variant_pdb(src_lines, core_rng, plug_rng, mut_dict):
    chain_a, chain_b = [], []
    for line in src_lines:
        if not line.startswith("ATOM  "):
            continue
        resnum = int(line[22:26])
        atom_name = line[12:16].strip()
        in_core = core_rng[0] <= resnum <= core_rng[1]
        in_plug = plug_rng[0] <= resnum <= plug_rng[1]
        if not (in_core or in_plug):
            continue

        out_line = line
        if resnum in mut_dict:
            if atom_name not in BACKBONE_PLUS_CB:
                continue
            out_line = line[:17] + f"{mut_dict[resnum]:>3s}" + line[20:]

        if in_core:
            chain_a.append(out_line[:21] + "A" + out_line[22:])
        else:
            chain_b.append(out_line[:21] + "B" + out_line[22:])

    return "".join(chain_a) + "TER\n" + "".join(chain_b) + "TER\nEND\n"


def verify_pdb(path: Path, expected_nres: int, mut_dict: dict):
    residues = {}
    for line in path.read_text().splitlines():
        if line.startswith("ATOM  "):
            ch = line[21]
            r = int(line[22:26])
            rn = line[17:20].strip()
            an = line[12:16].strip()
            residues.setdefault((ch, r, rn), set()).add(an)
    assert len(residues) == expected_nres, f"{path.name}: expected {expected_nres} res, got {len(residues)}"
    for (ch, r, rn), atoms in residues.items():
        for req in ("N", "CA", "C", "O"):
            assert req in atoms, f"{path.name}: missing {req} at {ch}:{r}"
    for r_mut, rn_mut in mut_dict.items():
        found = [rn for (ch, r, rn) in residues if r == r_mut]
        assert found == [rn_mut], f"{path.name}: expected {rn_mut} at {r_mut}, got {found}"
    print(f"Verified {path.name}: {expected_nres} residues, muts={mut_dict or 'WT'}")


def main():
    for vname, (src_pdb, core_rng, plug_rng, mut_dict) in SPECS.items():
        src_lines = src_pdb.read_text().splitlines(keepends=True)
        out_path = OUT_DIR / f"tesk_{vname}.pdb"
        out_path.write_text(build_variant_pdb(src_lines, core_rng, plug_rng, mut_dict))
        expected_n = (core_rng[1] - core_rng[0] + 1) + (plug_rng[1] - plug_rng[0] + 1)
        verify_pdb(out_path, expected_n, mut_dict)


if __name__ == "__main__":
    main()
