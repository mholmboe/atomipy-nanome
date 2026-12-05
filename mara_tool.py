# Glue code for a MARA Python tool imported from this repository.
# Declare every argument as text: the MARA test form has passed numbers as text,
# and the tool converts them itself. Use miller "none" for no slab.
from atomipy_nanome import run as _run


def run(mineral: str = "kaolinite", nx: str = "4", ny: str = "2", nz: str = "1",
        water_thickness: str = "0", miller: str = "none", layers: str = "1",
        vacuum: str = "20"):
    return _run(mineral, nx, ny, nz, water_thickness, miller, layers, vacuum)
