"""Build a mineral slab: unit cell -> replicate -> MINFF typing -> optional water."""
import contextlib
import io
import os
import tempfile
import zipfile

import atomipy as ap
from atomipy.gromacs.runner import stage_minff

from .pdb import to_pdb

_ATOMIPY_DIR = os.path.dirname(ap.__file__)
_UNIT_CELLS = os.path.join(_ATOMIPY_DIR, "structures", "minerals", "UC_conf")

# Parameter set the exported topology is staged and tested with.
FF_DEFINES = ["MINFF_k500"]
WATER_DEFINE = "SPCE"
_EM_MDP = """; Energy minimisation starting point
define        = {define}
integrator    = steep
nsteps        = 1000
cutoff-scheme = Verlet
coulombtype   = PME
rcoulomb      = {cutoff}
rvdw          = {cutoff}
pbc           = xyz
"""

# Friendly name -> bundled unit cell. Every entry is exercised by tests/test_build.py.
MINERALS = {
    "kaolinite": "Kaolinite_GII_0.0487.pdb",
    "dickite": "Dickite_GII_0.0973.pdb",
    "nacrite": "Nacrite_GII_0.0828.pdb",
    "pyrophyllite": "Pyrophyllite_Lee_Guggenheim_1981_GII_0.071.pdb",
    "talc": "Talc_GII_0.0748.pdb",
    "gibbsite": "Gibbsite_GII_0.0928.pdb",
    "brucite": "Brucite_GII_0.0027.pdb",
    "portlandite": "Portlandite_GII_0.012.pdb",
    "boehmite": "Boehmite_GII_0.0325.pdb",
    "diaspore": "Diaspore_GII_0.128.pdb",
    "goethite": "Goethite_GII_0.17.pdb",
    "quartz": "Quartz-alpha_GII_0.124.pdb",
    "corundum": "Corundum_GII_0.0237.pdb",
    "hematite": "Hematite_GII_0.0247.pdb",
}

MAX_ATOMS = 30000
MAX_WATER_THICKNESS = 100.0


def _topology_zip(atoms, box, pdb_text, path):
    """Zip a GROMACS topology, matching coordinates, em.mdp and the min.ff folder."""
    path = os.path.abspath(path)
    # write_gmx_top(split_system=True) counts water molecules by `resnum`, which
    # freshly solvated atoms lack. Without it every water collapses into "SOL 1".
    atoms = [dict(a, resnum=a["molid"]) for a in atoms]
    wet = any(a.get("resname") == "SOL" for a in atoms)
    defines = FF_DEFINES + ([WATER_DEFINE] if wet else [])
    # Keep the cutoff safely below half of the shortest box length.
    cutoff = min(1.0, round(0.045 * min(box[:3]), 2))
    with tempfile.TemporaryDirectory() as work:
        ap.write_gmx_top(atoms, Box=box, file_path=os.path.join(work, "system.top"),
                         split_system=True)
        ap.write_gro(atoms, box, os.path.join(work, "system.gro"))
        with open(os.path.join(work, "system.pdb"), "w") as handle:
            handle.write(pdb_text)
        with open(os.path.join(work, "em.mdp"), "w") as handle:
            handle.write(_EM_MDP.format(cutoff=cutoff,
                                        define=" ".join("-D" + d for d in defines)))
        stage_minff(work, defines=defines)
        with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as archive:
            for root, _, files in os.walk(work):
                for name in files:
                    if name.startswith("."):
                        continue
                    full = os.path.join(root, name)
                    archive.write(full, os.path.relpath(full, work))
    return path


def build_mineral(mineral="kaolinite", nx=4, ny=2, nz=1, water_thickness=0.0,
                  topology_path=None):
    """Build a periodic mineral slab, optionally with a water layer above it.

    Returns a dict with `pdb` (text), `summary` (dict) and `topology_zip` (path or None).
    """
    key = str(mineral).strip().lower()
    if key not in MINERALS:
        raise ValueError(f"unknown mineral '{mineral}'. Choose one of: {', '.join(sorted(MINERALS))}")
    replicas = [int(nx), int(ny), int(nz)]
    if min(replicas) < 1:
        raise ValueError("nx, ny and nz must all be at least 1")
    water_thickness = float(water_thickness)
    if not 0.0 <= water_thickness <= MAX_WATER_THICKNESS:
        raise ValueError(f"water_thickness must be between 0 and {MAX_WATER_THICKNESS} Angstrom")

    log = io.StringIO()
    with contextlib.redirect_stdout(log), contextlib.redirect_stderr(log):
        atoms, box = ap.import_auto(os.path.join(_UNIT_CELLS, MINERALS[key]))[:2]
        estimate = len(atoms) * replicas[0] * replicas[1] * replicas[2]
        if estimate > MAX_ATOMS:
            raise ValueError(f"{estimate} atoms requested; the limit is {MAX_ATOMS}")
        atoms, box = ap.replicate_system(atoms, box, replicate=replicas)[:2]
        atoms = ap.minff(atoms, box)
        mineral_atoms = len(atoms)
        charge = sum(a["charge"] for a in atoms)

        n_water = 0
        if water_thickness > 0:
            box = list(ap.Cell2Box_dim(box) if len(box) == 6 else box)
            if len(box) == 3:
                box = box + [0.0] * 6
            box[2] += water_thickness
            water = ap.solvate(box, solute_atoms=atoms, Box=box, max_solvent="max",
                               min_distance=2.0)
            n_water = len(water) // 3
            atoms = ap.update(atoms, water)
            if len(atoms) > MAX_ATOMS:
                raise ValueError(f"{len(atoms)} atoms after solvation; the limit is {MAX_ATOMS}")

        bond_index = ap.bond_angle(atoms, box)[1]
        bonds = [(int(row[0]), int(row[1])) for row in bond_index]
        cell = [float(v) for v in (ap.Box_dim2Cell(box) if len(box) == 9 else box)]
        if len(cell) == 3:
            cell += [90.0, 90.0, 90.0]
        pdb_text = to_pdb(atoms, cell, bonds)
        zip_path = _topology_zip(atoms, box, pdb_text, topology_path) if topology_path else None

    return {
        "pdb": pdb_text,
        "topology_zip": zip_path,
        "summary": {
            "mineral": key,
            "replicas": replicas,
            "atoms": len(atoms),
            "mineral_atoms": mineral_atoms,
            "water_molecules": n_water,
            "mineral_charge": round(charge, 4),
            "atom_types": sorted({a["type"] for a in atoms}),
            "cell_angstrom_degrees": [round(v, 3) for v in cell],
            "force_field": "MINFF" + (" + SPC/E" if n_water else ""),
        },
    }
