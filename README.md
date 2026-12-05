# atomipy-nanome

Build mineral slabs with [atomipy](https://github.com/mholmboe/atomipy) as a tool
for Nanome MARA: pick a mineral, replicate the unit cell, assign MINFF atom types
and charges, optionally add a water layer, and view the result in Nanome.

**Status: 0.1.0. Tested locally and as a MARA draft tool; not yet tried in Nanome XR.**

## Minerals

kaolinite, dickite, nacrite, pyrophyllite, talc, gibbsite, brucite, portlandite,
boehmite, diaspore, goethite, quartz, corundum, hematite

All can be built as periodic cells or (hkl) slabs. There is no surface
termination, substitution, ions or finite platelets yet.

## Arguments

| name | default | meaning |
|---|---|---|
| `mineral` | `kaolinite` | one of the names above |
| `nx`, `ny`, `nz` | `4`, `2`, `1` | unit cell replicas |
| `water_thickness` | `0` | extra height along c filled with water, in Angstrom (max 100) |
| `miller` | empty | surface indices such as `0 0 1`; empty or `none` keeps the unit cell orientation |
| `layers` | `1` | number of (hkl) layers in a slab; `nz` must then be 1 |
| `vacuum` | `20` | empty space above and below a slab, in Angstrom; `0` keeps it periodic |

Output is a JSON string with a summary, the PDB text and the names of the files
written (PDB, plus a zip with `system.top`, `system.gro`, `em.mdp` and `min.ff`).
Systems are limited to 30000 atoms.

Bonds that cross a periodic boundary are left out of the PDB `CONECT` records.
Hydrogens whose partner is across a boundary are shifted by a lattice vector in
the PDB so they stay attached, which can put them just outside the cell.

## Slabs

With `miller` set, the cell is reoriented so (hkl) faces z, and the cut is placed
where it breaks the fewest bonds. The summary reports `cut_bonds`.

Cuts that break no bonds: (001) of kaolinite, dickite, nacrite, pyrophyllite,
talc, gibbsite, brucite and portlandite, and (010) of boehmite.

If a surface does cut bonds, you still get a structure to look at, with a warning,
but no topology: the surface needs termination, and its atom types and charges
are provisional. With water added, the water also fills the vacuum.

## Command line

```bash
pip install .
```

```bash
atomipy-nanome kaolinite --nx 4 --ny 2 --miller "0 0 1" --layers 3 --vacuum 25
```

## Import into MARA

1. In MARA: Tools, then Import from GitHub.
2. Point it at `https://github.com/mholmboe/atomipy-nanome`.
3. MARA drafts its own script and argument types. Replace the script with
   `mara_tool.py` and set all eight arguments to string (the JSON tab is quickest).
4. Test with `miller` = `0 0 1`, `layers` = `3`, `vacuum` = `25`.

A draft tested this way in MARA returned the summary, showed the PDB in the 3D
viewer and produced the GROMACS zip.

## Tests

```bash
python -m unittest discover -s tests
```

The topology test runs `gmx grompp` when GROMACS is installed. It checks that the
input is accepted; it does not validate any simulation.

## Citation and licence

MIT. If you use MINFF, cite Holmboe, Lavauzelle and Swai, "MINFF: A Family of
Classical Force Fields for Minerals with Tunable Angle Terms", arXiv:2610.18220.
