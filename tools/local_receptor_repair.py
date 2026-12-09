#!/usr/bin/env python3
"""Repair one protein receptor locally, then prepare a Meeko PDBQT."""
import argparse
import subprocess
from pathlib import Path

from pdbfixer import PDBFixer
from openmm import LangevinMiddleIntegrator, LocalEnergyMinimizer, unit
from openmm.app import ForceField, NoCutoff, PDBFile, Simulation


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("input_pdb")
    parser.add_argument("--ph", type=float, default=7.4)
    args = parser.parse_args()
    if not 0 <= args.ph <= 14:
        parser.error("--ph must be between 0 and 14")
    source = Path(args.input_pdb)
    repaired = source.with_name(f"{source.stem}_repaired.pdb")
    pdbqt = repaired.with_suffix(".pdbqt")

    fixer = PDBFixer(filename=str(source))
    fixer.findMissingResidues()
    skipped = len(fixer.missingResidues)
    fixer.missingResidues = {}  # Never invent missing loops/terminal stretches.
    fixer.findNonstandardResidues(); fixer.replaceNonstandardResidues()
    fixer.findMissingAtoms()
    rebuilt = sum(len(atoms) for atoms in fixer.missingAtoms.values())
    fixer.addMissingAtoms(); fixer.addMissingHydrogens(args.ph)
    forcefield = ForceField("amber14-all.xml")
    system = forcefield.createSystem(fixer.topology, nonbondedMethod=NoCutoff, constraints=None)
    integrator = LangevinMiddleIntegrator(300 * unit.kelvin, 1 / unit.picosecond, .002 * unit.picoseconds)
    simulation = Simulation(fixer.topology, system, integrator)
    simulation.context.setPositions(fixer.positions)
    LocalEnergyMinimizer.minimize(simulation.context, maxIterations=100)
    positions = simulation.context.getState(getPositions=True).getPositions()
    with repaired.open("w") as handle:
        PDBFile.writeFile(fixer.topology, positions, handle, keepIds=True)
    subprocess.run(["mk_prepare_receptor.py", "--read_pdb", str(repaired), "--write_pdbqt", str(pdbqt)], check=True)
    atoms = [line for line in pdbqt.read_text().splitlines() if line.startswith(("ATOM", "HETATM"))]
    nonzero = sum(abs(float(line[70:76])) > 1e-6 for line in atoms)
    polar_h = sum(line[77:].strip() in {"HD", "HS"} for line in atoms)
    if not atoms or not nonzero or not polar_h:
        raise SystemExit("PDBQT quality check failed; do not use this output for docking.")
    print(f"Wrote {repaired.name} and {pdbqt.name}")
    print(f"Rebuilt {rebuilt} missing heavy atoms; did not model {skipped} missing-residue stretches.")


if __name__ == "__main__":
    main()
