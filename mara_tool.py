# Glue code for a MARA Python tool imported from this repository.
# Argument types: mineral and miller are text; nx, ny, nz and layers are
# integers; water_thickness and vacuum are numbers.
from atomipy_nanome import run as _run


def run(mineral: str = "kaolinite", nx: int = 4, ny: int = 2, nz: int = 1,
        water_thickness: float = 0.0, miller: str = "", layers: int = 1,
        vacuum: float = 20.0):
    return _run(mineral, nx, ny, nz, water_thickness, miller, layers, vacuum)
