"""Build a mineral slab: unit cell -> replicate -> MINFF typing -> optional water."""
import contextlib
import io
import os
import tempfile
import zipfile

import atomipy as ap
from atomipy.gromacs.runner import stage_minff

from .pdb import to_pdb
from .slab import MAX_LAYERS, MAX_VACUUM, build_slab, parse_miller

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


def _count_bonds(atoms, box):
    return len(ap.bond_angle(atoms, box)[1])


def build_mineral(mineral="kaolinite", nx=4, ny=2, nz=1, water_thickness=0.0,
                  topology_path=None, miller=None, layers=1, vacuum=20.0):
    """Build a periodic mineral cell or an (hkl) slab, optionally with water.

    With `miller` set, the unit cell is reoriented so (hkl) faces z, stacked
    `layers` times and given `vacuum` Angstrom of empty space (0 keeps it
    periodic along z). `nx` and `ny` then repeat the slab in its own plane.
    Without `miller`, `layers` and `vacuum` are ignored.

    No topology is written for a surface that cuts bonds, since such a surface
    still needs termination.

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

    hkl = None
    if miller is not None and str(miller).strip():
        hkl = parse_miller(miller)
        layers, vacuum = int(layers), float(vacuum)
        if not 1 <= layers <= MAX_LAYERS:
            raise ValueError(f"layers must be between 1 and {MAX_LAYERS}")
        if not 0.0 <= vacuum <= MAX_VACUUM:
            raise ValueError(f"vacuum must be between 0 and {MAX_VACUUM} Angstrom")
        if replicas[2] != 1:
            raise ValueError("nz must be 1 for a slab; use layers to make it thicker")

    log = io.StringIO()
    warnings_found = []
    cut_bonds = 0
    with contextlib.redirect_stdout(log), contextlib.redirect_stderr(log):
        atoms, box = ap.import_auto(os.path.join(_UNIT_CELLS, MINERALS[key]))[:2]
        estimate = len(atoms) * replicas[0] * replicas[1] * replicas[2]
        if hkl:
            estimate *= layers
        if estimate > MAX_ATOMS:
            raise ValueError(f"{estimate} atoms requested; the limit is {MAX_ATOMS}")
        if hkl:
            bulk, bulk_box = build_slab(atoms, box, hkl, layers, 0.0)
            atoms, box = build_slab(atoms, box, hkl, layers, vacuum)
        atoms, box = ap.replicate_system(atoms, box, replicate=replicas)[:2]
        if hkl and vacuum > 0:
            bulk, bulk_box = ap.replicate_system(bulk, bulk_box, replicate=replicas)[:2]
            cut_bonds = max(0, _count_bonds(bulk, bulk_box) - _count_bonds(atoms, box))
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
        if cut_bonds:
            warnings_found.append(
                f"this surface cuts {cut_bonds} bonds; it needs termination "
                "(for example protonation) before simulation, so atom types and "
                "charges are provisional and no topology was written")
        if abs(charge) > 0.01:
            warnings_found.append(f"the mineral carries a net charge of {charge:.3f} e")
        usable = not warnings_found
        zip_path = (_topology_zip(atoms, box, pdb_text, topology_path)
                    if topology_path and usable else None)

    return {
        "pdb": pdb_text,
        "topology_zip": zip_path,
        "summary": {
            "mineral": key,
            "replicas": replicas,
            "miller": list(hkl) if hkl else None,
            "layers": layers if hkl else None,
            "vacuum_angstrom": vacuum if hkl else None,
            "cut_bonds": cut_bonds,
            "warnings": warnings_found,
            "atoms": len(atoms),
            "mineral_atoms": mineral_atoms,
            "water_molecules": n_water,
            "mineral_charge": round(charge, 4),
            "atom_types": sorted({a["type"] for a in atoms}),
            "cell_angstrom_degrees": [round(v, 3) for v in cell],
            "force_field": "MINFF" + (" + SPC/E" if n_water else ""),
        },
    }
