9BP9 receptor preparation result

Files
-----
9BP9_repaired_minimized.pdb
    Repaired and minimized receptor structure.

9BP9_repaired_meeko.pdbqt
    Rigid receptor PDBQT prepared with Meeko for docking.

Preparation record
------------------
- The co-crystallized WCN ligand was removed before receptor preparation.
- Missing heavy atoms within existing residues were rebuilt.
- Missing residue stretches were intentionally not modeled.
- Hydrogens were added at pH 7.4.
- A short OpenMM minimization was performed.
- Meeko was used to prepare the final PDBQT.

PDBQT quality-control summary
------------------------------
- 14,304 ATOM/HETATM records
- 14,136 atoms with nonzero partial charges
- 2,616 polar hydrogens (HD/HS)
- 38 nitrogen atoms typed NA

Use
---
Use the PDBQT directly as a rigid receptor input for GNINA or AutoDock Vina.
The repaired PDB is included for inspection and reproducibility.
