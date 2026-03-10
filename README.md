# Post-Cofolding Structure Refinement Pipeline

Refine raw structures from Boltz-2 or ColabFold into validated, simulation-ready models.

## Pipeline

1. **PDBFixer** — add missing residues/atoms, fix nonstandard residues, add hydrogens at target pH
2. **OpenMM minimize** — energy minimization with Amber ff14SB (2000 steps steepest descent)
3. **PyRosetta FastRelax** — FastRelax with ref2015 score function, coordinate constraints
4. **Validation** — clashscore via MolProbity (if available) or PyRosetta fa_rep

## Install

```bash
conda env create -f environment.yml
conda activate post-cofolding
# PyRosetta requires a license — install separately:
# pip install pyrosetta-installer && python -c "import pyrosetta_installer; pyrosetta_installer.install_pyrosetta()"
```

## Usage

```bash
python refine.py input.cif --output refined.pdb --ph 7.4 --relax-cycles 1 --validate
```

### Options

| Flag | Default | Description |
|------|---------|-------------|
| `--output` | `refined.pdb` | Output PDB path |
| `--ph` | `7.4` | pH for protonation |
| `--relax-cycles` | `1` | FastRelax cycles |
| `--validate` | off | Run validation stage |
| `--skip-relax` | off | Skip PyRosetta FastRelax |
| `--report` | `refinement_report.json` | Report output path |

## Output

- `refined.pdb` — final refined structure
- `refinement_report.json` — per-stage RMSD, energy, clashscore

## Tests

```bash
pytest tests/ -v
```
