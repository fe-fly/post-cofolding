"""PDBFixer stage: add missing residues, atoms, fix nonstandard, add hydrogens."""

import os
import tempfile
from pathlib import Path

from pdbfixer import PDBFixer
from openmm.app import PDBFile


def fix_structure(input_path: str, output_path: str, ph: float = 7.4) -> dict:
    """Run PDBFixer on input structure.

    Returns dict with stage metadata.
    """
    input_path = str(Path(input_path).resolve())
    ext = Path(input_path).suffix.lower()

    if ext == ".cif":
        from openmm.app import PDBxFile
        fixer = PDBFixer(filename=input_path)
    else:
        fixer = PDBFixer(filename=input_path)

    fixer.findMissingResidues()
    fixer.findNonstandardResidues()
    fixer.replaceNonstandardResidues()
    fixer.removeHeterogens(False)
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(ph)

    missing_residues = len(fixer.missingResidues)
    missing_atoms = len(fixer.missingAtoms) if hasattr(fixer, 'missingAtoms') else 0

    with open(output_path, "w") as f:
        PDBFile.writeFile(fixer.topology, fixer.positions, f)

    return {
        "stage": "pdbfixer",
        "missing_residues_found": missing_residues,
        "ph": ph,
        "output": output_path,
    }
