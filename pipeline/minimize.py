"""Energy minimization stage using OpenMM with ff14SB."""

from pathlib import Path

import openmm
import openmm.app as app
import openmm.unit as unit


def minimize_structure(
    input_path: str, output_path: str, max_steps: int = 2000
) -> dict:
    """Energy minimize with Amber ff14SB, steepest descent (2000 steps).

    Returns dict with stage metadata including energy before/after.
    """
    pdb = app.PDBFile(input_path)

    forcefield = app.ForceField("amber14/protein.ff14SB.xml", "implicit/gbn2.xml")

    system = forcefield.createSystem(
        pdb.topology,
        nonbondedMethod=app.NoCutoff,
        constraints=app.HBonds,
    )

    integrator = openmm.LangevinMiddleIntegrator(
        300 * unit.kelvin, 1.0 / unit.picoseconds, 0.002 * unit.picoseconds
    )

    platform = openmm.Platform.getPlatformByName("CPU")
    simulation = app.Simulation(pdb.topology, system, integrator, platform)
    simulation.context.setPositions(pdb.positions)

    state_before = simulation.context.getState(getEnergy=True, getPositions=True)
    energy_before = state_before.getPotentialEnergy().value_in_unit(
        unit.kilojoules_per_mole
    )

    simulation.minimizeEnergy(maxIterations=max_steps)

    state_after = simulation.context.getState(getEnergy=True, getPositions=True)
    energy_after = state_after.getPotentialEnergy().value_in_unit(
        unit.kilojoules_per_mole
    )

    positions = state_after.getPositions()
    with open(output_path, "w") as f:
        app.PDBFile.writeFile(simulation.topology, positions, f)

    return {
        "stage": "minimize",
        "energy_before_kj_mol": round(energy_before, 2),
        "energy_after_kj_mol": round(energy_after, 2),
        "max_steps": max_steps,
        "output": output_path,
    }
