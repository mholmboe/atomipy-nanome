"""String-in, string-out entry point, the shape used by Nanome's example MARA tool."""
import json

from .core import build_mineral

# Forms that cannot send an empty field can send one of these for "no slab".
_NO_MILLER = {"", "none", "no", "-", "[]", "()", "0", "000", "0 0 0"}


def _value(given, default):
    """Treat a missing or blank form field as the default."""
    if given is None or str(given).strip() == "":
        return default
    return str(given).strip()


def run(mineral="kaolinite", nx="4", ny="2", nz="1", water_thickness="0",
        miller="", layers="1", vacuum="20", pdb_path="mineral.pdb",
        topology_path="mineral_gromacs.zip"):
    """Build a mineral cell or (hkl) slab, write a PDB and a GROMACS zip, return JSON.

    Pass an empty `topology_path` to skip the topology.
    """
    try:
        miller = _value(miller, "")
        if miller.lower() in _NO_MILLER:
            miller = ""
        result = build_mineral(_value(mineral, "kaolinite"), _value(nx, "4"),
                               _value(ny, "2"), _value(nz, "1"),
                               _value(water_thickness, "0"),
                               topology_path=topology_path or None,
                               miller=miller, layers=_value(layers, "1"),
                               vacuum=_value(vacuum, "20"))
    except ValueError as error:
        return json.dumps({"error": str(error)})
    with open(pdb_path, "w") as handle:
        handle.write(result["pdb"])
    files = [pdb_path] + ([result["topology_zip"]] if result["topology_zip"] else [])
    return json.dumps({"summary": result["summary"], "files": files, "pdb": result["pdb"]})
