#!/usr/bin/env python
"""Post-cofolding structure refinement pipeline.

Takes a raw structure from Boltz-2 or ColabFold (CIF/PDB) and outputs
a refined, validated structure ready for MD or docking.

Pipeline: PDBFixer -> OpenMM minimize -> PyRosetta FastRelax -> Validation
"""

import argparse
import json
import os
import sys
import tempfile
import time
from pathlib import Path


_PYROSETTA_INIT = False


def _ensure_pyrosetta():
    global _PYROSETTA_INIT
    if not _PYROSETTA_INIT:
        import pyrosetta
        pyrosetta.init("-mute all -ignore_unrecognized_res true", silent=True)
        _PYROSETTA_INIT = True


def compute_rmsd(pdb1: str, pdb2: str) -> float:
    """Compute CA RMSD between two PDB files using PyRosetta."""
    _ensure_pyrosetta()
    import pyrosetta
    from pyrosetta.rosetta.core.scoring import CA_rmsd

    pose1 = pyrosetta.pose_from_pdb(pdb1)
    pose2 = pyrosetta.pose_from_pdb(pdb2)
    return round(CA_rmsd(pose1, pose2), 4)


def main():
    parser = argparse.ArgumentParser(
        description="Post-cofolding structure refinement pipeline"
    )
    parser.add_argument("input", help="Input structure file (CIF or PDB)")
    parser.add_argument(
        "--output", "-o", default="refined.pdb", help="Output PDB path (default: refined.pdb)"
    )
    parser.add_argument(
        "--ph", type=float, default=7.4, help="pH for protonation (default: 7.4)"
    )
    parser.add_argument(
        "--relax-cycles", type=int, default=1, help="FastRelax cycles (default: 1)"
    )
    parser.add_argument(
        "--validate", action="store_true", help="Run validation after refinement"
    )
    parser.add_argument(
        "--report", default="refinement_report.json",
        help="Output report JSON path (default: refinement_report.json)",
    )
    parser.add_argument(
        "--skip-relax", action="store_true",
        help="Skip PyRosetta FastRelax stage",
    )

    args = parser.parse_args()

    input_path = str(Path(args.input).resolve())
    if not os.path.exists(input_path):
        print(f"Error: input file not found: {input_path}", file=sys.stderr)
        sys.exit(1)

    output_path = str(Path(args.output).resolve())
    report_path = str(Path(args.report).resolve())

    report = {"stages": [], "input": input_path, "output": output_path}
    tmpdir = tempfile.mkdtemp(prefix="refine_")

    # --- Stage 1: PDBFixer ---
    print("[1/4] PDBFixer: fixing structure...")
    from pipeline.fix import fix_structure

    fixed_pdb = os.path.join(tmpdir, "fixed.pdb")
    fix_result = fix_structure(input_path, fixed_pdb, ph=args.ph)
    report["stages"].append(fix_result)
    print(f"      Done. Missing residues found: {fix_result['missing_residues_found']}")

    # --- Stage 2: Energy minimization ---
    print("[2/4] OpenMM: energy minimization (ff14SB, 2000 steps)...")
    from pipeline.minimize import minimize_structure

    minimized_pdb = os.path.join(tmpdir, "minimized.pdb")
    min_result = minimize_structure(fixed_pdb, minimized_pdb)
    min_result["rmsd_from_fixed"] = compute_rmsd(fixed_pdb, minimized_pdb)
    report["stages"].append(min_result)
    print(
        f"      Done. Energy: {min_result['energy_before_kj_mol']:.1f} -> "
        f"{min_result['energy_after_kj_mol']:.1f} kJ/mol"
    )

    # --- Stage 3: FastRelax ---
    if not args.skip_relax:
        print(f"[3/4] PyRosetta: FastRelax ({args.relax_cycles} cycle(s))...")
        from pipeline.relax import relax_structure

        relaxed_pdb = os.path.join(tmpdir, "relaxed.pdb")
        relax_result = relax_structure(
            minimized_pdb, relaxed_pdb, cycles=args.relax_cycles
        )
        relax_result["rmsd_from_minimized"] = compute_rmsd(
            minimized_pdb, relaxed_pdb
        )
        report["stages"].append(relax_result)
        print(
            f"      Done. Score: {relax_result['score_before']:.1f} -> "
            f"{relax_result['score_after']:.1f} REU"
        )
        final_pdb = relaxed_pdb
    else:
        print("[3/4] Skipping FastRelax (--skip-relax)")
        final_pdb = minimized_pdb

    # --- Stage 4: Validation ---
    if args.validate:
        print("[4/4] Validating refined structure...")
        from pipeline.validate import validate_structure

        val_result = validate_structure(final_pdb)
        report["stages"].append(val_result)
        print(
            f"      Done. Total score: {val_result['total_score_REU']:.1f} REU, "
            f"fa_rep/res: {val_result['fa_rep_per_residue']:.4f}"
        )
    else:
        print("[4/4] Skipping validation (use --validate to enable)")

    # Copy final to output
    import shutil
    shutil.copy2(final_pdb, output_path)
    print(f"\nRefined structure written to: {output_path}")

    # Write report
    with open(report_path, "w") as f:
        json.dump(report, f, indent=2)
    print(f"Report written to: {report_path}")


if __name__ == "__main__":
    main()
