import importlib.util
import sys
import tempfile
import unittest
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem


REPO_ROOT = Path(__file__).resolve().parent.parent


def load_script_module(filename: str, module_name: str):
    spec = importlib.util.spec_from_file_location(module_name, REPO_ROOT / filename)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def pdbqt_atom(index: int, x: float, y: float, z: float) -> str:
    return f"ATOM  {index:5d}  C   LIG A   1    {x:8.3f}{y:8.3f}{z:8.3f}  0.00  0.00    0.000 C\n"


class LigandGeometryGuardTests(unittest.TestCase):
    def test_conformer_guard_accepts_normal_embedded_molecule(self):
        module = load_script_module("1_ConformerGeneration.py", "confgen_geometry_guard_normal")
        mol = Chem.AddHs(Chem.MolFromSmiles("CCO"))
        self.assertEqual(AllChem.EmbedMolecule(mol, AllChem.ETKDGv3()), 0)

        valid, reason = module.validate_conformer_geometry(mol, 0)

        self.assertTrue(valid, reason)

    def test_conformer_guard_rejects_stretched_hypervalent_bond(self):
        module = load_script_module("1_ConformerGeneration.py", "confgen_geometry_guard")
        mol = Chem.AddHs(Chem.MolFromSmiles("c1ccccc1S(F)(F)(F)(F)F"))
        self.assertEqual(AllChem.EmbedMolecule(mol, AllChem.ETKDGv3()), 0)
        conf = mol.GetConformer()
        sulfur = next(atom.GetIdx() for atom in mol.GetAtoms() if atom.GetSymbol() == "S")
        fluorine = next(atom.GetIdx() for atom in mol.GetAtoms() if atom.GetSymbol() == "F")
        sulfur_position = conf.GetAtomPosition(sulfur)
        conf.SetAtomPosition(fluorine, (sulfur_position.x + 4.2, sulfur_position.y, sulfur_position.z))

        valid, reason = module.validate_conformer_geometry(mol, 0)

        self.assertFalse(valid)
        self.assertIn("implausible bonded distance", reason)

    def test_pdbqt_guards_reject_overlapping_atoms_even_when_large_ligands_allowed(self):
        module = load_script_module("3_Complete_batch_docking.py", "docking_geometry_guard")
        with tempfile.TemporaryDirectory() as tmpdir:
            pdbqt = Path(tmpdir) / "collapsed.pdbqt"
            pdbqt.write_text(pdbqt_atom(1, 0, 0, 0) + pdbqt_atom(2, 0.001, 0, 0), encoding="utf-8")

            eligible, excluded = module.filter_pdbqt_ligands(
                [str(pdbqt)], max_atoms=1, max_torsions=0, allow_large_ligands=True
            )

        self.assertEqual(eligible, [])
        self.assertEqual(len(excluded), 1)
        self.assertIn("invalid PDBQT geometry", excluded[0]["reasons"][0])


if __name__ == "__main__":
    unittest.main()
