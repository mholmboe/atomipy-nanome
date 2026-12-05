# Paste into the script field of a MARA Python tool after importing this repository.
# Arguments (all strings): mineral, nx, ny, nz, water_thickness, miller, layers, vacuum
from atomipy_nanome import run as _run


def run(mineral="kaolinite", nx="4", ny="2", nz="1", water_thickness="0",
        miller="", layers="1", vacuum="20"):
    return _run(mineral, nx, ny, nz, water_thickness, miller, layers, vacuum)
