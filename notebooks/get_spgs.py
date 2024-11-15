from ase import Atoms
from pymatgen.io.ase import AseAtomsAdaptor
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
import sys
import ase.io
import argparse

def SpacegroupAnalyzerWrapper(config: Atoms, symprec: float) -> str:
    """Wrapper to the pymatgen spacegroup-analyzer.

    Args:
        config:
        symprec

    """
    Analyzer = SpacegroupAnalyzer(
        AseAtomsAdaptor.get_structure(config), symprec=symprec
    )
    try:
        symbol = Analyzer.get_space_group_symbol()
        return symbol
    except:
        return "Failed"


def get_spacegroups(ats, symprec):
    return [SpacegroupAnalyzerWrapper(at, symprec) for at in ats]


parser = argparse.ArgumentParser()
parser.add_argument(
    "-e",
    "--every",
    type=int,
    default=1,
    help="View only every xth structure"
)
parser.add_argument(
    "-p",
    "--symprec",
    type=float,
    default=0.3,
    help="Precision of symmetry analyzer"
)
parser.add_argument(
    "file"
)

args = parser.parse_args()
ats = ase.io.read(args.file, index=f"::{args.every}")

print(get_spacegroups(ats, args.symprec))