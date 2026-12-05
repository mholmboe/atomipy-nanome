"""Miller-index slabs: choose where to cut, then build with atomipy's make_slab."""
import math
import re

import atomipy as ap
import numpy as np

MAX_INDEX = 5
MAX_LAYERS = 20
MAX_VACUUM = 200.0


def parse_miller(text):
    """Accept '001', '0 0 1', '(1,-1,0)' or four Miller-Bravais indices."""
    cleaned = str(text).strip().strip("()[]{}").strip()
    if re.fullmatch(r"\d{3}", cleaned):
        values = [int(c) for c in cleaned]
    else:
        parts = [p for p in re.split(r"[\s,;]+", cleaned) if p]
        if not all(re.fullmatch(r"[+-]?\d+", p) for p in parts):
            raise ValueError(f"cannot read Miller indices from '{text}'; use for example '0 0 1'")
        values = [int(p) for p in parts]
    if len(values) == 4:
        h, k, i, l = values
        if i != -(h + k):
            raise ValueError("Miller-Bravais indices need i = -(h + k)")
        values = [h, k, l]
    if len(values) != 3 or not any(values):
        raise ValueError("give three Miller indices, not all zero, for example '0 0 1'")
    if max(abs(v) for v in values) > MAX_INDEX:
        raise ValueError(f"Miller indices are limited to +/-{MAX_INDEX}")
    divisor = math.gcd(*values)
    return tuple(v // divisor for v in values)


def _cell_vectors(box):
    """Rows a, b, c for a 3-, 6- or 9-element atomipy box."""
    if len(box) == 6:
        box = ap.Cell2Box_dim(box)
    box = [float(v) for v in box] + [0.0] * (9 - len(box))
    lx, ly, lz, _, _, xy, _, xz, yz = box
    return np.array([[lx, 0.0, 0.0], [xy, ly, 0.0], [xz, yz, lz]])


def shift_to_best_cut(atoms, box, hkl):
    """Move the crystal so the (hkl) cut breaks as few bonds as possible.

    make_slab cuts at the cell boundary, which may run through a layer. Every gap
    between atom planes along (hkl) is a candidate; the one crossed by the fewest
    bonds wins, and the widest gap breaks ties. The widest gap alone is not
    enough: in brucite it runs through the Mg-O bonds.
    """
    vectors = _cell_vectors(box)
    index = np.array(hkl, dtype=float)
    cart = np.array([[a["x"], a["y"], a["z"]] for a in atoms], dtype=float)
    frac = cart @ np.linalg.inv(vectors)

    # Bonds are found in a 3x3x3 supercell so small cells have no self-images.
    big, big_box = ap.replicate_system(atoms, box, replicate=[3, 3, 3])[:2]
    big_vectors = _cell_vectors(big_box)
    big_cart = np.array([[a["x"], a["y"], a["z"]] for a in big], dtype=float)
    pairs = np.array([[int(r[0]), int(r[1])] for r in ap.bond_angle(big, big_box)[1]])
    delta = (big_cart[pairs[:, 1]] - big_cart[pairs[:, 0]]) @ np.linalg.inv(big_vectors)
    delta = (delta - np.round(delta)) @ big_vectors          # minimum image
    start = np.mod(big_cart[pairs[:, 0]] @ np.linalg.inv(vectors) @ index, 1.0)
    span = delta @ np.linalg.inv(vectors) @ index

    phase = np.sort(np.mod(frac @ index, 1.0))
    gaps = np.diff(np.append(phase, phase[0] + 1.0))
    best = None
    for plane, gap in zip(phase, gaps):
        if gap < 1e-3:
            continue
        cut = np.mod(plane + gap / 2.0, 1.0)
        low, high = np.minimum(start, start + span), np.maximum(start, start + span)
        crossings = int(np.sum(np.floor(high - cut) - np.floor(low - cut)))
        rank = (crossings, -round(float(gap), 6))
        if best is None or rank < best[0]:
            best = (rank, cut)

    frac = np.mod(frac - best[1] * index / index.dot(index), 1.0)
    moved = frac @ vectors
    return [dict(a, x=float(p[0]), y=float(p[1]), z=float(p[2])) for a, p in zip(atoms, moved)]


def build_slab(atoms, box, hkl, layers, vacuum):
    atoms = shift_to_best_cut(atoms, box, hkl)
    return ap.make_slab(atoms, box, hkl, layers=layers, vacuum=vacuum, gromacs_box=True)
