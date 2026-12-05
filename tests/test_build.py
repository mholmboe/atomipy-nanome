import json
import os
import shutil
import subprocess
import tempfile
import unittest
import zipfile

import gemmi

from atomipy_nanome import MINERALS, build_mineral, run
from atomipy_nanome.slab import parse_miller


class BuildTests(unittest.TestCase):
    def test_every_listed_mineral_builds_neutral_and_parses(self):
        for name in MINERALS:
            with self.subTest(mineral=name):
                result = build_mineral(name, 3, 3, 2)
                summary = result["summary"]
                self.assertAlmostEqual(summary["mineral_charge"], 0.0, places=2)
                structure = gemmi.read_pdb_string(result["pdb"])
                parsed = [a for c in structure[0] for r in c for a in r]
                self.assertEqual(len(parsed), summary["atoms"])
                self.assertFalse([a for a in parsed if a.element.name == "X"])
                self.assertIn("CONECT", result["pdb"])

    def test_water_and_topology(self):
        with tempfile.TemporaryDirectory() as work:
            path = os.path.join(work, "top.zip")
            result = build_mineral("kaolinite", 4, 2, 1, 20, topology_path=path)
            self.assertGreater(result["summary"]["water_molecules"], 100)
            with zipfile.ZipFile(path) as archive:
                names = archive.namelist()
                top = archive.read("system.top").decode()
            molecules = top.split("[ molecules ]")[1]
            counts = dict(line.split() for line in molecules.splitlines()
                          if line.strip() and not line.startswith(";"))
            self.assertEqual(int(counts["SOL"]), result["summary"]["water_molecules"])
            for expected in ("system.top", "system.gro", "system.pdb", "min.ff/forcefield.itp"):
                self.assertIn(expected, names)

    @unittest.skipUnless(shutil.which("gmx"), "GROMACS not installed")
    def test_topologies_pass_grompp(self):
        cases = [(name, 0) for name in MINERALS] + [("kaolinite", 20)]
        for name, water in cases:
            with self.subTest(mineral=name, water=water), tempfile.TemporaryDirectory() as work:
                path = os.path.join(work, "top.zip")
                build_mineral(name, 5, 4, 3, water, topology_path=path)
                self._grompp(path, work)

    def test_natural_cleavage_planes_cut_no_bonds(self):
        planes = {"kaolinite": "001", "dickite": "001", "nacrite": "001",
                  "pyrophyllite": "001", "talc": "001", "gibbsite": "001",
                  "brucite": "001", "portlandite": "001", "boehmite": "010"}
        for name, plane in planes.items():
            with self.subTest(mineral=name):
                summary = build_mineral(name, 3, 3, 1, miller=plane, layers=2)["summary"]
                self.assertEqual(summary["cut_bonds"], 0)
                self.assertEqual(summary["warnings"], [])
                self.assertAlmostEqual(summary["mineral_charge"], 0.0, places=2)

    def test_slab_leaves_the_requested_vacuum(self):
        summary_pdb = build_mineral("kaolinite", 2, 2, 1, miller="0 0 1", layers=2, vacuum=25)
        structure = gemmi.read_pdb_string(summary_pdb["pdb"])
        z = [a.pos.z for c in structure[0] for r in c for a in r]
        self.assertAlmostEqual(structure.cell.c - (max(z) - min(z)), 25.0, places=1)

    def test_periodic_oriented_cell_keeps_every_bond(self):
        flat = build_mineral("quartz", 3, 3, 1, miller="110", layers=2, vacuum=0)
        bulk = build_mineral("quartz", 3, 3, 2)
        self.assertEqual(flat["summary"]["atoms"], bulk["summary"]["atoms"])
        self.assertAlmostEqual(flat["summary"]["mineral_charge"], 0.0, places=2)
        self.assertEqual(flat["summary"]["atom_types"], bulk["summary"]["atom_types"])

    def test_cut_surface_warns_and_writes_no_topology(self):
        with tempfile.TemporaryDirectory() as work:
            path = os.path.join(work, "top.zip")
            result = build_mineral("quartz", 3, 3, 1, miller="001", topology_path=path)
            self.assertGreater(result["summary"]["cut_bonds"], 0)
            self.assertTrue(result["summary"]["warnings"])
            self.assertIsNone(result["topology_zip"])
            self.assertFalse(os.path.exists(path))

    def test_miller_input(self):
        for text in ("001", "(0 0 1)", "0,0,1", "0 0 0 1", "002"):
            self.assertEqual(parse_miller(text), (0, 0, 1), text)
        for text in ("000", "abc", "1 2", "1 1 1 1", "9 0 0"):
            with self.assertRaises(ValueError, msg=text):
                parse_miller(text)
        self.assertIn("error", json.loads(run("kaolinite", nz="2", miller="001")))
        self.assertIn("error", json.loads(run("kaolinite", miller="001", layers="0")))

    @unittest.skipUnless(shutil.which("gmx"), "GROMACS not installed")
    def test_slab_topologies_pass_grompp(self):
        cases = [("kaolinite", "001", 20, 0), ("kaolinite", "001", 20, 10),
                 ("talc", "001", 20, 0), ("brucite", "001", 20, 0),
                 ("boehmite", "010", 20, 0), ("quartz", "110", 0, 0)]
        for name, plane, vacuum, water in cases:
            with self.subTest(mineral=name, water=water), tempfile.TemporaryDirectory() as work:
                path = os.path.join(work, "top.zip")
                build_mineral(name, 5, 5, 1, water, topology_path=path,
                              miller=plane, layers=3, vacuum=vacuum)
                self._grompp(path, work)

    def _grompp(self, path, work):
        with zipfile.ZipFile(path) as archive:
            archive.extractall(work)
        done = subprocess.run(
            ["gmx", "grompp", "-f", "em.mdp", "-c", "system.gro",
             "-p", "system.top", "-o", "em.tpr"],
            cwd=work, capture_output=True, text=True)
        self.assertEqual(done.returncode, 0, done.stderr[-1500:])

    def test_blank_and_placeholder_form_fields(self):
        for miller in ("", "none", "[]", "0 0 0", None):
            output = json.loads(run("kaolinite", "", "", "", "", pdb_path=os.devnull,
                                    topology_path="", miller=miller, layers="", vacuum=""))
            self.assertIsNone(output["summary"]["miller"], miller)
            self.assertEqual(output["summary"]["atoms"], 272)

    def test_no_loose_hydrogens(self):
        cases = [dict(miller="001", layers=3, vacuum=25), dict(),
                 dict(water_thickness=20), dict(mineral="brucite", miller="001")]
        for case in cases:
            with self.subTest(**case):
                pdb = build_mineral(**{"mineral": "kaolinite", "nx": 4, "ny": 3, **case})["pdb"]
                bonded = {int(line[6:11]) for line in pdb.splitlines()
                          if line.startswith("CONECT")}
                structure = gemmi.read_pdb_string(pdb)
                loose = [a.serial for c in structure[0] for r in c for a in r
                         if a.element.name == "H" and a.serial not in bonded]
                self.assertEqual(loose, [])

    def test_bad_input_returns_error(self):
        self.assertIn("error", json.loads(run("unobtainium")))
        self.assertIn("error", json.loads(run("kaolinite", nx="0")))
        self.assertIn("error", json.loads(run("kaolinite", nx="999", ny="999")))


if __name__ == "__main__":
    unittest.main()
