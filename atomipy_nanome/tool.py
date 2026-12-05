"""String-in, string-out entry point, the shape used by Nanome's example MARA tool."""
import json

from .core import build_mineral


def run(mineral="kaolinite", nx="4", ny="2", nz="1", water_thickness="0",
        miller="", layers="1", vacuum="20", pdb_path="mineral.pdb",
        topology_path="mineral_gromacs.zip"):
    """Build a mineral cell or (hkl) slab, write a PDB and a GROMACS zip, return JSON.

    Pass an empty `topology_path` to skip the topology.
    """
    try:
        result = build_mineral(mineral, nx, ny, nz, water_thickness,
                               topology_path=topology_path or None,
                               miller=miller, layers=layers, vacuum=vacuum)
    except ValueError as error:
        return json.dumps({"error": str(error)})
    with open(pdb_path, "w") as handle:
        handle.write(result["pdb"])
    files = [pdb_path] + ([result["topology_zip"]] if result["topology_zip"] else [])
    return json.dumps({"summary": result["summary"], "files": files, "pdb": result["pdb"]})
