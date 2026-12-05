import json
import os
import shutil
import subprocess
import tempfile
import unittest
import zipfile

import gemmi

from atomipy_nanome import MINERALS, build_mineral, run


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
                with zipfile.ZipFile(path) as archive:
                    archive.extractall(work)
                done = subprocess.run(
                    ["gmx", "grompp", "-f", "em.mdp", "-c", "system.gro",
                     "-p", "system.top", "-o", "em.tpr"],
                    cwd=work, capture_output=True, text=True)
                self.assertEqual(done.returncode, 0, done.stderr[-1500:])

    def test_bad_input_returns_error(self):
        self.assertIn("error", json.loads(run("unobtainium")))
        self.assertIn("error", json.loads(run("kaolinite", nx="0")))
        self.assertIn("error", json.loads(run("kaolinite", nx="999", ny="999")))


if __name__ == "__main__":
    unittest.main()
