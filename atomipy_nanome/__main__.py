import argparse
import json

from .core import MINERALS
from .tool import run


def main():
    parser = argparse.ArgumentParser(prog="atomipy-nanome", description="Build a mineral slab")
    parser.add_argument("mineral", choices=sorted(MINERALS))
    parser.add_argument("--nx", default="4")
    parser.add_argument("--ny", default="2")
    parser.add_argument("--nz", default="1")
    parser.add_argument("--water", default="0", help="water layer thickness in Angstrom")
    parser.add_argument("--miller", default="", help="surface indices, e.g. '0 0 1'")
    parser.add_argument("--layers", default="1", help="slab layers (with --miller)")
    parser.add_argument("--vacuum", default="20", help="vacuum in Angstrom (with --miller)")
    args = parser.parse_args()
    output = json.loads(run(args.mineral, args.nx, args.ny, args.nz, args.water,
                            args.miller, args.layers, args.vacuum))
    if "error" in output:
        raise SystemExit(output["error"])
    output.pop("pdb")
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
