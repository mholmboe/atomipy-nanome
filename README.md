# atomipy-nanome

Build mineral slabs with [atomipy](https://github.com/mholmboe/atomipy) as a tool
for Nanome MARA: pick a mineral, replicate the unit cell, assign MINFF atom types
and charges, optionally add a water layer, and view the result in Nanome.

**Status: 0.1.0, tested locally only. Not yet run inside MARA or Nanome.**

## Minerals

kaolinite, dickite, nacrite, pyrophyllite, talc, gibbsite, brucite, portlandite,
boehmite, diaspore, goethite, quartz, corundum, hematite

All are periodic slabs or cells; no edge termination, substitution or ions yet.

## Arguments

| name | default | meaning |
|---|---|---|
| `mineral` | `kaolinite` | one of the names above |
| `nx`, `ny`, `nz` | `4`, `2`, `1` | unit cell replicas |
| `water_thickness` | `0` | water layer added along c, in Angstrom (max 100) |

Output is a JSON string with a summary, the PDB text and the names of the files
written (PDB, plus a zip with `system.top`, `system.gro`, `em.mdp` and `min.ff`).
Systems are limited to 30000 atoms.

Bonds that cross a periodic boundary are left out of the PDB `CONECT` records.

## Command line

```bash
pip install .
```

```bash
atomipy-nanome kaolinite --nx 4 --ny 2 --water 20
```

## Import into MARA

1. In MARA: Tools, then Import from GitHub.
2. Point it at `https://github.com/mholmboe/atomipy-nanome`.
3. Use `mara_tool.py` as the script and declare its arguments.

Whether MARA keeps the written files, and how it displays the returned PDB text,
still has to be checked in a real account.

## Tests

```bash
python -m unittest discover -s tests
```

The topology test runs `gmx grompp` when GROMACS is installed. It checks that the
input is accepted; it does not validate any simulation.

## Citation and licence

MIT. If you use MINFF, cite Holmboe, Lavauzelle and Swai, "MINFF: A Family of
Classical Force Fields for Minerals with Tunable Angle Terms", arXiv:2610.18220.
