#  This source file is part of the Avogadro project
#  This source code is released under the 3-Clause BSD License, (see "LICENSE").
#  https://github.com/ghutchis/avogadro-bouquet/

"""Entry point for the avogadro-bouquet plugin."""

import argparse

from .run import run


def main():
    parser = argparse.ArgumentParser("avogadro-bouquet")
    parser.add_argument("feature")
    parser.add_argument("--lang", nargs="?", default="en")
    parser.add_argument("--debug", action="store_true")
    args = parser.parse_args()
    run(args)


def setup():
    """Download the AIMNet2 model weights so the first search does not stall.

    Avogadro runs this once after installing the plugin. It builds the AIMNet2
    calculator the same way Bouquet does and evaluates a water molecule, which
    fetches and caches the weights (in ~/.cache/aimnet, or $AIMNET_CACHE_DIR).
    """
    from aimnet.calculators import AIMNet2ASE
    from ase import Atoms

    print("Downloading AIMNet2 model weights (this may take a moment)...")
    water = Atoms(
        "OHH",
        positions=[
            [0.000, 0.000, 0.119],
            [0.000, 0.757, -0.477],
            [0.000, -0.757, -0.477],
        ],
    )
    water.calc = AIMNet2ASE("aimnet2", charge=0)
    water.get_potential_energy()
    print("AIMNet2 setup complete.")
