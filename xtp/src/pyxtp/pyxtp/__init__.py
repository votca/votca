# -*- coding: utf-8 -*-

import logging

from .__version__ import __version__
try:
    from .xtp import xtp
except ModuleNotFoundError as err:
    # pyxtp.results and the window (pyxtp.gui) also work on a computer
    # without VOTCA; the calculator does not
    if err.name != "pyxtp_binds":
        raise
    _missing = err

    def xtp(*args, **kwargs):
        raise ModuleNotFoundError(
            "the xtp calculator needs the xtp bindings (pyxtp_binds) of a "
            "VOTCA installation", name="pyxtp_binds") from _missing
from .visualization import Visualization

logging.getLogger(__name__).addHandler(logging.NullHandler())

__author__ = "Bjoern Baumeier"

__all__ = ['xtp','Visualization']
