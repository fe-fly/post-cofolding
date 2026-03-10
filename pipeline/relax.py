"""Rosetta FastRelax stage using PyRosetta."""

from pathlib import Path

import pyrosetta
from pyrosetta.rosetta.core.scoring import ScoreFunctionFactory
from pyrosetta.rosetta.protocols.relax import FastRelax
from pyrosetta.rosetta.core.scoring.constraints import (
    CoordinateConstraint,
)
from pyrosetta.rosetta.core.scoring import coordinate_constraint


_INIT_DONE = False


def _ensure_init():
    global _INIT_DONE
    if not _INIT_DONE:
        pyrosetta.init(
            "-mute all -ignore_unrecognized_res true",
            silent=True,
        )
        _INIT_DONE = True


def relax_structure(
    input_path: str, output_path: str, cycles: int = 1
) -> dict:
    """Run FastRelax with ref2015, coordinate constraints.

    Returns dict with stage metadata including score before/after.
    """
    _ensure_init()

    pose = pyrosetta.pose_from_pdb(input_path)

    sfxn = ScoreFunctionFactory.create_score_function("ref2015")

    score_before = sfxn(pose)

    # Add coordinate constraints to prevent large deviations
    from pyrosetta.rosetta.protocols.relax import FastRelax as FR
    from pyrosetta.rosetta.core.id import AtomID
    from pyrosetta.rosetta.core.scoring.func import HarmonicFunc
    from pyrosetta.rosetta.numeric import xyzVector_double_t

    sfxn.set_weight(coordinate_constraint, 1.0)

    for i in range(1, pose.total_residue() + 1):
        if pose.residue(i).is_protein():
            ca_idx = pose.residue(i).atom_index("CA")
            atom_id = AtomID(ca_idx, i)
            xyz = pose.residue(i).xyz(ca_idx)
            anchor_id = AtomID(1, 1)
            func = HarmonicFunc(0.0, 1.0)
            cst = CoordinateConstraint(
                atom_id, anchor_id, xyz, func
            )
            pose.add_constraint(cst)

    relax = FastRelax()
    relax.set_scorefxn(sfxn)
    relax.max_iter(cycles * 200)

    relax.apply(pose)

    score_after = sfxn(pose)

    pose.dump_pdb(output_path)

    return {
        "stage": "fastrelax",
        "score_before": round(score_before, 2),
        "score_after": round(score_after, 2),
        "cycles": cycles,
        "output": output_path,
    }
