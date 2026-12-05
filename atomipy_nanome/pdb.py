"""Minimal strict PDB writer (element columns and CONECT records for viewers)."""
import math

import gemmi

# Bonds longer than this in plain Cartesian space cross a periodic boundary.
# Drawing them would put a stick across the whole cell.
MAX_DRAWN_BOND = 2.6


def _element(atom):
    name = (atom.get("element") or "").strip()
    if not name:
        raise ValueError(f"atom {atom.get('index')} has no element")
    return name.upper()


def _rejoin_hydrogens(atoms, cell, bonds):
    """Return atoms with each hydrogen placed next to its partner across a boundary.

    A hydrogen whose oxygen sits on the opposite side of the periodic box would
    otherwise be drawn as a loose dot. It is moved by whole lattice vectors, so
    the periodic structure is unchanged. The input atoms are not modified.
    """
    unit = gemmi.UnitCell(*cell)
    shown = list(atoms)
    for i, j in bonds:
        for h, partner in ((i, j), (j, i)):
            if _element(atoms[h]) != "H" or _element(atoms[partner]) == "H":
                continue
            here = gemmi.Position(atoms[h]["x"], atoms[h]["y"], atoms[h]["z"])
            there = gemmi.Position(atoms[partner]["x"], atoms[partner]["y"],
                                   atoms[partner]["z"])
            a, b = unit.fractionalize(here), unit.fractionalize(there)
            shift = [round(a.x - b.x), round(a.y - b.y), round(a.z - b.z)]
            if any(shift):
                moved = unit.orthogonalize(gemmi.Fractional(
                    a.x - shift[0], a.y - shift[1], a.z - shift[2]))
                shown[h] = dict(atoms[h], x=moved.x, y=moved.y, z=moved.z)
    return shown


def to_pdb(atoms, cell, bonds):
    """Return PDB text. `cell` is [a, b, c, alpha, beta, gamma] in Angstrom/degrees."""
    a, b, c, alpha, beta, gamma = cell
    atoms = _rejoin_hydrogens(atoms, cell, bonds)
    lines = [
        "REMARK   Built with atomipy (atomipy-nanome)",
        f"CRYST1{a:9.3f}{b:9.3f}{c:9.3f}{alpha:7.2f}{beta:7.2f}{gamma:7.2f} P 1           1",
    ]
    for serial, atom in enumerate(atoms, start=1):
        element = _element(atom)
        name = str(atom.get("type") or element)[:4]
        if len(name) < 4:
            name = " " + name
        resname = str(atom.get("resname") or "MIN")[:3]
        resnum = (int(atom.get("molid") or 1) - 1) % 9999 + 1
        record = "HETATM"
        lines.append(
            f"{record}{serial:5d} {name:<4s} {resname:>3s} A{resnum:4d}    "
            f"{atom['x']:8.3f}{atom['y']:8.3f}{atom['z']:8.3f}"
            f"{1.0:6.2f}{0.0:6.2f}          {element:>2s}"
        )

    partners = {}
    for i, j in bonds:
        p, q = atoms[i], atoms[j]
        if math.dist((p["x"], p["y"], p["z"]), (q["x"], q["y"], q["z"])) > MAX_DRAWN_BOND:
            continue
        partners.setdefault(i + 1, set()).add(j + 1)
        partners.setdefault(j + 1, set()).add(i + 1)
    for serial in sorted(partners):
        linked = sorted(partners[serial])
        for k in range(0, len(linked), 4):
            lines.append(f"CONECT{serial:5d}" + "".join(f"{n:5d}" for n in linked[k:k + 4]))
    lines.append("END")
    return "\n".join(lines) + "\n"
