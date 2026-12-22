"""Reading, analysing and comparing dftgwbse results (orb files).

Needs neither the xtp bindings nor a GUI:

    from pyxtp.results import OrbFile, pair_states

    orb = OrbFile("molecule.orb")
    states = orb.states["bse_uks"]
    states.energies, states.oscillator_strengths, states.s2
    states.transitions(0)          # dominant transitions of state 1
    states.ntos(0)                 # its natural transition orbitals
"""

from .basis import Basis, overlap
from .compare import Pair, pair_states
from .grid import Grid, evaluate, write_cube
from .orbfile import NTO, OrbFile, StateSet, Transition
from .text import describe

__all__ = ["Basis", "Grid", "NTO", "OrbFile", "Pair", "StateSet",
           "Transition", "describe", "evaluate", "overlap", "pair_states", "write_cube"]
