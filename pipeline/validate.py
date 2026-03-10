"""Validation stage: clashscore via PyRosetta (fa_rep / packstat)."""

import subprocess
import shutil
from pathlib import Path

import pyrosetta
from pyrosetta.rosetta.core.scoring import ScoreFunctionFactory


_INIT_DONE = False


def _ensure_init():
    global _INIT_DONE
    if not _INIT_DONE:
        pyrosetta.init(
            "-mute all -ignore_unrecognized_res true",
            silent=True,
        )
        _INIT_DONE = True


def _try_molprobity(pdb_path: str) -> dict | None:
    """Try to run MolProbity clashscore if available."""
    clashscore_bin = shutil.which("molprobity.clashscore") or shutil.which("clashscore")
    if clashscore_bin is None:
        return None
    try:
        result = subprocess.run(
            [clashscore_bin, pdb_path],
            capture_output=True, text=True, timeout=120,
        )
        for line in result.stdout.splitlines():
            if "clashscore" in line.lower():
                parts = line.strip().split("=")
                if len(parts) == 2:
                    return {"clashscore": float(parts[1].strip())}
    except Exception:
        pass
    return None


def validate_structure(pdb_path: str) -> dict:
    """Validate structure, report clashscore and energy metrics.

    Uses MolProbity if available, otherwise PyRosetta fa_rep as proxy.
    """
    _ensure_init()

    pose = pyrosetta.pose_from_pdb(pdb_path)

    sfxn = ScoreFunctionFactory.create_score_function("ref2015")
    total_score = sfxn(pose)

    # Extract per-term scores
    from pyrosetta.rosetta.core.scoring import ScoreType
    fa_rep = pose.energies().total_energies()[ScoreType.fa_rep]
    fa_atr = pose.energies().total_energies()[ScoreType.fa_atr]

    n_residues = pose.total_residue()
    fa_rep_per_res = fa_rep / max(n_residues, 1)

    result = {
        "stage": "validation",
        "total_score_REU": round(total_score, 2),
        "fa_rep": round(fa_rep, 2),
        "fa_atr": round(fa_atr, 2),
        "fa_rep_per_residue": round(fa_rep_per_res, 4),
        "n_residues": n_residues,
        "method": "pyrosetta",
    }

    # Try MolProbity
    mp = _try_molprobity(pdb_path)
    if mp:
        result.update(mp)
        result["method"] = "molprobity"

    return result
