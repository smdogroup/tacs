"""
Read the nodal data and connectivity of TACS ``.f5`` files into numpy arrays.

This module is not specific to any post-processing task. :func:`loadF5`
returns an :class:`F5Data` object holding the continuous (nodal) variables,
the element connectivity and the component names of a file;
:func:`selectComponents` turns component names, glob patterns or ids into
element and node masks.
"""

import fnmatch
import os
import warnings
from dataclasses import dataclass

import numpy as np

from tacs import TACS

_LINE_LAYOUTS = (
    TACS.LINE_ELEMENT,
    TACS.LINE_QUADRATIC_ELEMENT,
    TACS.LINE_CUBIC_ELEMENT,
)
_TRI_LAYOUTS = (TACS.TRI_ELEMENT, TACS.TRI_QUADRATIC_ELEMENT, TACS.TRI_CUBIC_ELEMENT)
_QUAD_LAYOUTS = (
    TACS.QUAD_ELEMENT,
    TACS.QUAD_QUADRATIC_ELEMENT,
    TACS.QUAD_CUBIC_ELEMENT,
    TACS.QUAD_QUARTIC_ELEMENT,
    TACS.QUAD_QUINTIC_ELEMENT,
)
_SOLID_LAYOUTS = (
    TACS.TETRA_ELEMENT,
    TACS.TETRA_QUADRATIC_ELEMENT,
    TACS.TETRA_CUBIC_ELEMENT,
    TACS.HEXA_ELEMENT,
    TACS.HEXA_QUADRATIC_ELEMENT,
    TACS.HEXA_CUBIC_ELEMENT,
    TACS.HEXA_QUARTIC_ELEMENT,
    TACS.HEXA_QUINTIC_ELEMENT,
    TACS.PENTA_ELEMENT,
    TACS.PENTA_QUADRATIC_ELEMENT,
    TACS.PENTA_CUBIC_ELEMENT,
)

_COORD_NAMES = ("X", "Y", "Z")
_FORCE_NAMES = ("fx", "fy", "fz")
_MOMENT_NAMES = ("mx", "my", "mz")
_RFORCE_NAMES = ("rfx", "rfy", "rfz")
_RMOMENT_NAMES = ("rmx", "rmy", "rmz")


@dataclass(frozen=True)
class F5Data:
    """
    Nodal data and connectivity read from a TACS f5 file.

    Attributes
    ----------
    fileName : str
        Path of the file the data was read from.
    varNames : tuple of str
        Names of the continuous (nodal) variables, one per column of ``data``.
    data : numpy.ndarray
        Continuous data, shape ``(numNodes, numVars)``, ``float64``.
    comps : numpy.ndarray
        Component id of every element, shape ``(numElements,)``.
    ltypes : numpy.ndarray
        Element layout id (``ElementLayout`` enum) of every element.
    ptr : numpy.ndarray
        CSR offsets into ``conn``, shape ``(numElements + 1,)``.
    conn : numpy.ndarray
        Flattened element connectivity, indexing rows of ``data``.
    componentNames : tuple of str
        Name of every component, indexed by the values in ``comps``.
    """

    fileName: str
    varNames: tuple
    data: np.ndarray
    comps: np.ndarray
    ltypes: np.ndarray
    ptr: np.ndarray
    conn: np.ndarray
    componentNames: tuple

    @property
    def numNodes(self):
        """Number of nodes (rows of ``data``)."""
        return self.data.shape[0]

    @property
    def numElements(self):
        """Number of elements."""
        return self.comps.shape[0]

    def has(self, *names):
        """Return True if every named variable is present."""
        return all(name in self.varNames for name in names)

    def columns(self, names):
        """Return several nodal variables as an ``(numNodes, len(names))`` array."""
        idx = [self.varNames.index(name) for name in names]
        return self.data[:, idx]


def loadF5(fileName):
    """
    Read the nodal data and connectivity of a TACS f5 file.

    Parameters
    ----------
    fileName : str
        Path to the ``.f5`` file written by :class:`tacs.TACS.ToFH5` or
        pyTACS ``writeSolution``.

    Returns
    -------
    F5Data
        Connectivity and continuous nodal data as ``float64`` copies.

    Raises
    ------
    FileNotFoundError
        If ``fileName`` does not exist.
    ValueError
        If the file is not a valid f5 file, or was written without
        connectivity or continuous nodal data.
    """
    if not os.path.isfile(fileName):
        raise FileNotFoundError(f"f5 file '{fileName}' does not exist")

    loader = TACS.FH5Loader()
    loader.loadData(fileName)
    comps, ltypes, ptr, conn = loader.getConnectivity()
    try:
        varString, fdata = loader.getContinuousData()
    except ValueError as exc:
        raise ValueError(
            f"'{fileName}' contains no continuous nodal data; re-write the file "
            "with the pyTACS options writeNodes=True and writeLoads=True"
        ) from exc

    # Copy out of the loader-owned float32 buffer
    data = np.array(fdata, dtype=np.float64)
    varNames = tuple(name.strip() for name in varString.split(","))
    numComp = loader.getNumComponents()
    names = tuple(loader.getComponentName(i) for i in range(numComp))

    return F5Data(
        fileName=fileName,
        varNames=varNames,
        data=data,
        comps=np.asarray(comps, dtype=np.intp),
        ltypes=np.asarray(ltypes, dtype=np.intp),
        ptr=np.asarray(ptr, dtype=np.intp),
        conn=np.asarray(conn, dtype=np.intp),
        componentNames=names,
    )


def _nodalCoordinates(data):
    """Return the nodal coordinates ``(numNodes, 3)`` stored in an f5 file."""
    if not data.has(*_COORD_NAMES):
        raise ValueError(
            f"'{data.fileName}' has no nodal coordinates; re-write the file with "
            "the pyTACS option writeNodes=True (TACS_OUTPUT_NODES)"
        )
    return np.array(data.columns(_COORD_NAMES))


def _nodalLoads(data, includeReactions=None):
    """
    Return the external nodal forces and moments stored in an f5 file.

    Parameters
    ----------
    data : F5Data
        Data read with :func:`loadF5`.
    includeReactions : bool or None
        ``True`` adds the support reactions (``rfx ... rmz``) to the applied
        loads and raises if they are absent; ``False`` never adds them;
        ``None`` (default) adds them when present and warns otherwise.

    Returns
    -------
    F : numpy.ndarray
        Nodal forces, shape ``(numNodes, 3)``.
    M : numpy.ndarray
        Nodal moments, shape ``(numNodes, 3)`` (zeros if the element type
        has no rotational degrees of freedom).
    reactionMask : numpy.ndarray or None
        Boolean mask of the nodes carrying a non-zero reaction when reactions
        were added, otherwise ``None``.
    """
    if not data.has(*_FORCE_NAMES):
        raise ValueError(
            f"'{data.fileName}' has no nodal loads (fx, fy, fz); re-write the "
            "file with the pyTACS option writeLoads=True (TACS_OUTPUT_LOADS)"
        )
    F = np.array(data.columns(_FORCE_NAMES))
    if data.has(*_MOMENT_NAMES):
        M = np.array(data.columns(_MOMENT_NAMES))
    else:
        warnings.warn(
            f"'{data.fileName}' has no nodal moments (mx, my, mz); assuming zero",
            stacklevel=2,
        )
        M = np.zeros_like(F)

    hasReactions = data.has(*_RFORCE_NAMES)
    if includeReactions is None:
        usedReactions = hasReactions
        if not hasReactions:
            warnings.warn(
                f"'{data.fileName}' has no reactions (rfx, rfy, rfz); continuing "
                "with applied loads only. Write the file with writeReactions=True "
                "to include them",
                stacklevel=2,
            )
    elif includeReactions and not hasReactions:
        raise ValueError(
            f"'{data.fileName}' has no reactions (rfx, rfy, rfz); re-write the "
            "file with the pyTACS option writeReactions=True "
            "(TACS_OUTPUT_REACTIONS) or pass includeReactions=False"
        )
    else:
        usedReactions = bool(includeReactions)

    reactionMask = None
    if usedReactions:
        R = data.columns(_RFORCE_NAMES)
        F += R
        reactionMask = np.any(R != 0.0, axis=1)
        if data.has(*_RMOMENT_NAMES):
            RM = data.columns(_RMOMENT_NAMES)
            M += RM
            reactionMask |= np.any(RM != 0.0, axis=1)

    if not (np.all(np.isfinite(F)) and np.all(np.isfinite(M))):
        raise ValueError(
            f"'{data.fileName}' contains non-finite nodal loads; the solution "
            "may not have converged"
        )
    return F, M, reactionMask


def _elementNodeCounts(data):
    """Return the number of connectivity slots of every element."""
    return data.ptr[1:] - data.ptr[:-1]


def _loadCarryingSlotCounts(data):
    """
    Return, per element, the number of leading connectivity slots that hold
    physical nodes. RBE2/RBE3 elements append Lagrange-multiplier nodes that
    carry constraint residuals instead of loads; these are dropped.
    """
    counts = _elementNodeCounts(data).copy()
    isRBE2 = data.ltypes == TACS.RBE2_ELEMENT
    isRBE3 = data.ltypes == TACS.RBE3_ELEMENT
    counts[isRBE2] -= (counts[isRBE2] - 1) // 2
    counts[isRBE3] -= 1
    return counts


def _slotsOfElements(data, elemMask, slotCounts):
    """Return the flattened connectivity slot indices of the masked elements."""
    elems = np.flatnonzero(elemMask)
    starts = data.ptr[elems]
    lens = slotCounts[elems]
    total = int(lens.sum())
    if total == 0:
        return np.zeros(0, dtype=np.intp)
    offsets = np.arange(total) - np.repeat(np.cumsum(lens) - lens, lens)
    return np.repeat(starts, lens) + offsets


def listComponents(data):
    """
    Return ``[(componentName, numElements), ...]`` for an f5 data set.

    Parameters
    ----------
    data : F5Data or str
        Loaded data or the path of an f5 file.
    """
    if isinstance(data, str):
        data = loadF5(data)
    counts = np.bincount(data.comps, minlength=len(data.componentNames))
    return [(name, int(counts[i])) for i, name in enumerate(data.componentNames)]


def _matchComponent(item, lowered):
    """Return the indices of the components matched by one name or pattern."""
    pattern = str(item).lower()
    matches = [i for i, name in enumerate(lowered) if name == pattern]
    if not matches:
        matches = [
            i for i, name in enumerate(lowered) if fnmatch.fnmatchcase(name, pattern)
        ]
    if not matches:
        # Same rule as pyTACS.selectCompIDs: a case-insensitive substring
        matches = [i for i, name in enumerate(lowered) if pattern in name]
    return matches


def selectComponents(data, components=None):
    """
    Build element and node masks for a subset of components.

    Parameters
    ----------
    data : F5Data
        Data read with :func:`loadF5`.
    components : None, str, int or sequence of str/int
        Components to keep. ``None`` keeps everything. Strings are matched
        case-insensitively: first exactly, then as ``fnmatch`` glob patterns
        (``"WING_U_SKIN*"``) and finally as substrings, the rule of
        ``pyTACS.selectCompIDs`` (``"SPAR"`` selects every spar). Integers
        are component ids.

    Returns
    -------
    elemMask : numpy.ndarray
        Boolean mask over elements.
    nodeMask : numpy.ndarray
        Boolean mask over nodes. A node is selected if it is a load-carrying
        node of any selected element, whatever the element type. The
        Lagrange-multiplier slots of RBE2/RBE3 elements are excluded.

    Raises
    ------
    ValueError
        If a component name or id matches nothing.
    """
    names = data.componentNames
    if components is None:
        elemMask = np.ones(data.numElements, dtype=bool)
    else:
        if isinstance(components, (str, int, np.integer)):
            components = [components]
        lowered = [name.lower() for name in names]
        selected = set()
        for item in components:
            if isinstance(item, (int, np.integer)):
                if not 0 <= int(item) < len(names):
                    raise ValueError(
                        f"component id {item} out of range [0, {len(names) - 1}]"
                    )
                selected.add(int(item))
                continue
            matches = _matchComponent(item, lowered)
            if not matches:
                preview = ", ".join(names[:20])
                more = ", ..." if len(names) > 20 else ""
                raise ValueError(
                    f"component '{item}' matched none of the {len(names)} "
                    f"components in '{data.fileName}': {preview}{more}"
                )
            selected.update(matches)
        elemMask = np.isin(data.comps, np.fromiter(selected, dtype=np.intp))

    slots = _slotsOfElements(data, elemMask, _loadCarryingSlotCounts(data))
    nodeMask = np.zeros(data.numNodes, dtype=bool)
    nodeMask[data.conn[slots]] = True
    if not nodeMask.any():
        raise ValueError("no nodes selected")
    return elemMask, nodeMask
