"""
Post-processing utilities for TACS ``.f5`` solution files.

Currently provides shear / bending-moment / torque (VMT) diagrams for
wing-like structures, for single load cases and as an envelope over several
cases, see :mod:`tacs.postprocess.vmt`. matplotlib is only imported when a
plot is requested.
"""

from .f5 import F5Data, listComponents, loadF5, selectComponents
from .plotting import plotVMT, plotVMTReport
from .vmt import (
    VMTEnvelope,
    VMTResult,
    computeEnvelope,
    computeVMT,
    computeVMTCases,
    computeVMTFromF5,
    deduceVMTAxis,
    scaleVMTResult,
    writeVMTCsv,
    writeVMTEnvelopeCsv,
)

__all__ = [
    "F5Data",
    "VMTEnvelope",
    "VMTResult",
    "computeEnvelope",
    "computeVMT",
    "computeVMTCases",
    "computeVMTFromF5",
    "deduceVMTAxis",
    "listComponents",
    "loadF5",
    "plotVMT",
    "plotVMTReport",
    "scaleVMTResult",
    "selectComponents",
    "writeVMTCsv",
    "writeVMTEnvelopeCsv",
]
