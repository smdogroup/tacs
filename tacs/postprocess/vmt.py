r"""
Shear, bending-moment and torque (VMT) diagrams from TACS ``.f5`` files.

This module reduces the nodal load field stored in a TACS ``.f5`` solution
file to the beam quantities used to sanity-check a wing-like structure: the
shear force ``V``, bending moment ``M`` and torque ``T`` along a
piecewise-linear beam axis, together with the other three components of the
resultant force and moment.

Method
------
The beam axis is a polyline of ``npts`` vertices from root to tip, so it has
``npts - 1`` straight segments. A station is a point on one segment, at arc
length ``s`` along the axis. Every node is assigned the arc length of its
closest point on the axis; the nodes whose arc length exceeds that of the
station are outboard of it, and the applied nodal loads (``fx, fy, fz, mx,
my, mz``) and, when present, the support reactions (``rfx ... rmz``) of all
outboard nodes are summed about the station point :math:`\mathbf{x}_s`:

.. math::

    \mathbf{F}(s) = \sum_{i\ \mathrm{outboard}} \mathbf{f}_i, \qquad
    \mathbf{Mom}(s) = \sum_{i\ \mathrm{outboard}} \left[\mathbf{m}_i +
    (\mathbf{x}_i - \mathbf{x}_s) \times \mathbf{f}_i\right]

The resultants are resolved in a local frame made of the axis tangent
:math:`\hat{t}` (root to tip), the vertical axis :math:`\hat{v}` (the
user-supplied vertical direction with its component along :math:`\hat{t}`
removed) and the bending axis :math:`\hat{b} = \hat{v} \times \hat{t}`:

.. math::

    V = \mathbf{F} \cdot \hat{v}, \qquad
    M = \mathbf{Mom} \cdot \hat{b}, \qquad
    T = \mathbf{Mom} \cdot \hat{t}

The remaining components are the axial force :math:`\mathbf{F} \cdot
\hat{t}`, the in-plane shear force :math:`\mathbf{F} \cdot \hat{b}` and the
in-plane bending moment :math:`\mathbf{Mom} \cdot \hat{v}`. The frame
:math:`(\hat{t}, \hat{b}, \hat{v})` is right-handed and ``dM/ds = V`` holds
exactly along a segment.

Sign convention: with the default vertical direction ``(0, 0, -1)``, a
cantilever along ``+x`` with an upward tip load ``P`` in ``+z`` gives
``V = -P`` and ``M = +P (L - s)``, i.e. an upward load gives a negative shear
force and a positive (hogging) bending moment. Choose ``verticalDir`` to
point along the main load to get positive shear.

Kinks
^^^^^
Where the axis changes direction, the local frame changes with it. Every
interior vertex of the axis therefore produces two rows in the result at
the same arc length: the same free body resolved once in the frame of the
inboard segment and once in the frame of the outboard segment, whether or
not a station was requested there. The step between the two rows is the
change of reference frame, as at the side-of-body junction of a swept wing
box. The result can hence have more rows than ``numStations``;
``VMTResult.segment`` says which segment each row belongs to.

Deduced beam axis
^^^^^^^^^^^^^^^^^
When no axis is given, :func:`computeVMTFromF5` and :func:`computeVMTCases`
deduce one from the nodal coordinates with :func:`deduceVMTAxis`. The span
direction is taken as the global axis with the largest extent of the nodes,
ignoring the vertical direction, and the root is the end at which the
support reactions act; both can be overridden with ``spanDir``. The axis
passes through a fixed fraction of the local chord, measured from the
leading edge, at mid-depth of the section. The leading edge is the end of
the chord with the smaller global ``x`` coordinate unless ``chordDir`` says
otherwise.

Notes
-----
* The loads written to the f5 file (pyTACS option ``writeLoads``) are the
  total external nodal loads the solution is in equilibrium with, including
  the consistent nodal loads of pressure and inertial loads. They are only
  meaningful after the problem has been solved.
* Reactions (``writeReactions``) are genuine external forces acting on the
  structure, so summing loads and reactions over the whole model gives zero.
  Nodes that project onto the root vertex are excluded from the root
  station, which therefore reports the total applied load rather than zero.
  Supports that project outboard of the root (behind a swept root, say)
  are summed at the root and cancel part of the applied load; start the
  axis inboard of them or pass ``includeReactions=False``.
* A station that coincides with a ring of nodes treats that ring as inboard
  (the reported value is the outboard limit). Use ``stationMode="midpoint"``
  or explicit ``stations`` if the inboard limit is wanted.
* The f5 writer zeroes the load rows of constrained degrees of freedom, and
  the reactions balance only the remaining loads. External load applied
  directly at constrained nodes (for example the inertial load lumped on the
  clamped root nodes) is therefore not recoverable from the file. For a
  cantilever root this only affects the load share of the root node ring.
* Coordinates and loads are stored as ``float32`` in the f5 file; all sums are
  performed in ``float64``.

Examples
--------
Python::

    from tacs.postprocess import computeVMTFromF5, loadF5, plotVMT

    data = loadF5("pullup_000.f5")
    result = computeVMTFromF5(
        data, axisPts=[[4.0, 0.0, 0.0], [4.0, 0.0, 13.8]], verticalDir=[0, -1, 0]
    )
    plotVMT(result, data, fileName="pullup_vmt.pdf")

Several load cases with an envelope, written as a multi-page PDF::

    from tacs.postprocess import computeVMTCases, plotVMTReport

    results = computeVMTCases(
        ["pullup_000.f5", "pushover_000.f5", "gust_000.f5"],
        axisPts=[[4.0, 0.0, 0.0], [4.0, 0.0, 13.8]],
        verticalDir=[0, -1, 0],
    )
    plotVMTReport(results, "vmt_report.pdf", data=data)

Let the axis be deduced from the mesh instead, at the quarter chord::

    result = computeVMTFromF5(data, verticalDir=[0, -1, 0], chordFraction=0.25)

Command line::

    python -m tacs.postprocess pullup_000.f5 pushover_000.f5 --axis 4 0 0  4 0 13.8 \
        --vertical-dir 0 -1 0 --num-stations 30 --output vmt_report.pdf
    python -m tacs.postprocess pullup_000.f5 --vertical-dir 0 -1 0 \
        --chord-fraction 0.25 --output vmt.pdf
"""

import csv
import os
import warnings
from dataclasses import dataclass, fields, replace

import numpy as np

from .f5 import _nodalCoordinates, _nodalLoads, loadF5, selectComponents

_DIAGRAM_KEYS = ("V", "M", "T")


# ---------------------------------------------------------------------------
# Result container
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class VMTResult:
    """
    Resultant loads at stations along a beam axis.

    Attributes
    ----------
    s : numpy.ndarray
        Arc length of every row along the beam axis, shape ``(N,)``. Rows are
        sorted by ``s``; each interior axis vertex contributes two rows at the
        same ``s``, see the module documentation.
    segment : numpy.ndarray
        Index of the axis segment every row belongs to, shape ``(N,)``.
    localForce : numpy.ndarray
        Resultant force in the local frame, ``(N, 3)``: axial force
        ``F . tangent``, in-plane shear ``F . bendingAxis`` and the shear
        force ``V = F . verticalAxis``.
    localMoment : numpy.ndarray
        Resultant moment in the local frame, ``(N, 3)``: torque
        ``T = Mom . tangent``, bending moment ``M = Mom . bendingAxis`` and
        in-plane bending moment ``Mom . verticalAxis``.
    force, moment : numpy.ndarray
        Resultant force and moment (about the station point) of all nodes
        projecting outboard of the station in global coordinates, ``(N, 3)``.
    stationPoints, tangent, bendingAxis, verticalAxis : numpy.ndarray
        Station point and local unit frame of every row, each ``(N, 3)``.
    nodeS : numpy.ndarray
        Arc-length coordinate of the closest axis point of every node passed
        to the kernel.
    axisPoints : numpy.ndarray
        Beam axis vertices after removing zero-length segments.
    axisLength : float
        Total arc length of the beam axis.
    verticalDir : numpy.ndarray
        The unit vertical direction the result was computed with.
    includeReactions : bool or None
        Whether reactions were part of the summed loads (``None`` when the
        kernel was called directly with user arrays).
    elemMask : numpy.ndarray or None
        Elements of the f5 file whose nodes were summed, when the result was
        computed from a file.
    lengthScale : float
        Factor every length of the result has been multiplied by, see
        :func:`scaleVMTResult`; ``1`` for model units.
    """

    s: np.ndarray
    segment: np.ndarray
    localForce: np.ndarray
    localMoment: np.ndarray
    force: np.ndarray
    moment: np.ndarray
    stationPoints: np.ndarray
    tangent: np.ndarray
    bendingAxis: np.ndarray
    verticalAxis: np.ndarray
    nodeS: np.ndarray
    axisPoints: np.ndarray
    axisLength: float
    verticalDir: np.ndarray
    includeReactions: object = None
    elemMask: object = None
    lengthScale: float = 1.0

    @property
    def V(self):
        """Shear force ``F . verticalAxis`` at every row."""
        return self.localForce[:, 2]

    @property
    def M(self):
        """Bending moment ``Mom . bendingAxis`` at every row."""
        return self.localMoment[:, 1]

    @property
    def T(self):
        """Torque ``Mom . tangent`` at every row."""
        return self.localMoment[:, 0]

    @property
    def axialForce(self):
        """Axial force ``F . tangent`` at every row."""
        return self.localForce[:, 0]

    @property
    def inPlaneShear(self):
        """In-plane shear force ``F . bendingAxis`` at every row."""
        return self.localForce[:, 1]

    @property
    def inPlaneMoment(self):
        """In-plane bending moment ``Mom . verticalAxis`` at every row."""
        return self.localMoment[:, 2]

    def asDict(self):
        """Return the row arrays as a dict keyed by CSV column name."""
        table = {
            "s": self.s,
            "V": self.V,
            "M": self.M,
            "T": self.T,
            "axialForce": self.axialForce,
            "inPlaneShear": self.inPlaneShear,
            "inPlaneMoment": self.inPlaneMoment,
        }
        for prefix, array in (
            ("F", self.force),
            ("M", self.moment),
            ("", self.stationPoints),
            ("t", self.tangent),
            ("b", self.bendingAxis),
            ("v", self.verticalAxis),
        ):
            for k, axis in enumerate("xyz"):
                table[f"{prefix}{axis}"] = array[:, k]
        table["segment"] = self.segment
        return table


# ---------------------------------------------------------------------------
# Input checks shared by the kernel and the axis deduction
# ---------------------------------------------------------------------------
def _checkNodalArrays(X, F=None, M=None, nodeMask=None):
    """Validate and mask nodal coordinates and, optionally, loads."""
    X = np.asarray(X, dtype=np.float64)
    if X.ndim != 2 or X.shape[1] != 3:
        raise ValueError(f"X must have shape (n, 3), got {X.shape}")
    arrays = [X]
    if F is not None:
        F = np.asarray(F, dtype=np.float64)
        M = np.zeros_like(F) if M is None else np.asarray(M, dtype=np.float64)
        if F.shape != X.shape or M.shape != X.shape:
            raise ValueError(
                f"F and M must have the same shape as X {X.shape}, got {F.shape} "
                f"and {M.shape}"
            )
        arrays += [F, M]
    if nodeMask is not None:
        nodeMask = np.asarray(nodeMask, dtype=bool)
        if nodeMask.shape != (X.shape[0],):
            raise ValueError(
                f"nodeMask must have shape ({X.shape[0]},), got {nodeMask.shape}"
            )
        arrays = [a[nodeMask] for a in arrays]
    if arrays[0].shape[0] == 0:
        raise ValueError("no nodes selected")
    if not all(np.all(np.isfinite(a)) for a in arrays):
        raise ValueError("X, F and M must be finite")
    return arrays[0] if F is None else tuple(arrays)


def _checkDirection(name, value):
    """Return ``value`` as a finite, non-zero float64 3-vector."""
    vec = np.asarray(value, dtype=np.float64).ravel()
    if vec.shape != (3,) or not np.all(np.isfinite(vec)):
        raise ValueError(f"{name} must be a finite 3-vector")
    if np.linalg.norm(vec) == 0.0:
        raise ValueError(f"{name} must be non-zero")
    return vec


def _checkScale(name, value):
    """Return ``value`` as a float after checking it is a positive finite number."""
    try:
        scale = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{name} must be a positive number, got {value!r}") from exc
    if not np.isfinite(scale) or scale <= 0.0:
        raise ValueError(f"{name} must be a positive number, got {value!r}")
    return scale


# ---------------------------------------------------------------------------
# Axis geometry
# ---------------------------------------------------------------------------
def _prepareAxis(axisPts):
    """Validate the axis polyline and return its segment data."""
    pts = np.asarray(axisPts, dtype=np.float64)
    if pts.ndim != 2 or pts.shape[1] != 3 or pts.shape[0] < 2:
        raise ValueError(
            "axisPts must be an (npts, 3) array with at least two points, got "
            f"shape {pts.shape}"
        )
    if not np.all(np.isfinite(pts)):
        raise ValueError("axisPts contains non-finite values")
    d = np.diff(pts, axis=0)
    segLen = np.linalg.norm(d, axis=1)
    if segLen.max() <= 0.0:
        raise ValueError("all axis points coincide; the beam axis has zero length")
    keep = segLen > 1e-12 * segLen.max()
    starts = pts[:-1][keep]
    d = d[keep]
    segLen = segLen[keep]
    cleanPts = np.vstack([starts, pts[-1:]])
    tangents = d / segLen[:, None]
    sAxis = np.concatenate([[0.0], np.cumsum(segLen)])
    return starts, d, segLen, tangents, sAxis, cleanPts


def _projectToPolyline(X, starts, d, segLen, sAxis):
    """Return the arc-length coordinate of the closest axis point per node."""
    bestD2 = np.full(X.shape[0], np.inf)
    bestS = np.zeros(X.shape[0])
    for j in range(len(segLen)):
        w = X - starts[j]
        tpar = np.clip((w @ d[j]) / (segLen[j] * segLen[j]), 0.0, 1.0)
        diff = w - tpar[:, None] * d[j]
        d2 = np.einsum("ij,ij->i", diff, diff)
        update = d2 < bestD2
        bestD2 = np.where(update, d2, bestD2)
        bestS = np.where(update, sAxis[j] + tpar * segLen[j], bestS)
    return bestS


def _makeStations(axisLength, numStations, stations, stationMode):
    """Return the sorted station arc lengths."""
    if stations is not None:
        s = np.asarray(stations, dtype=np.float64).ravel()
        if s.size == 0 or not np.all(np.isfinite(s)):
            raise ValueError("stations must be a non-empty array of finite values")
        if s.min() < 0.0 or s.max() > axisLength:
            raise ValueError(
                f"stations must lie within [0, {axisLength}] (the axis arc length)"
            )
        return np.sort(s)
    numStations = int(numStations)
    if numStations < 1:
        raise ValueError("numStations must be at least 1")
    if stationMode == "endpoint":
        return np.linspace(0.0, axisLength, numStations)
    if stationMode == "midpoint":
        return (np.arange(numStations) + 0.5) * axisLength / numStations
    raise ValueError(
        f"stationMode must be 'endpoint' or 'midpoint', got '{stationMode}'"
    )


def _localFrame(verticalDir, tangent, segmentIndex):
    """Return the unit vertical and bending axes of one segment."""
    v = verticalDir - np.dot(verticalDir, tangent) * tangent
    norm = np.linalg.norm(v)
    if norm <= 1e-8 * np.linalg.norm(verticalDir):
        raise ValueError(
            f"verticalDir {verticalDir.tolist()} is parallel to axis segment "
            f"{segmentIndex}; choose a vertical direction perpendicular to the axis"
        )
    v = v / norm
    b = np.cross(v, tangent)
    return v, b


# ---------------------------------------------------------------------------
# Deduced beam axis
# ---------------------------------------------------------------------------
def _deduceSpanDir(X, verticalDir):
    """Return the global axis with the largest node extent, ignoring the vertical."""
    extent = np.ptp(X, axis=0)
    extent[int(np.argmax(np.abs(verticalDir)))] = -1.0
    spanDir = np.zeros(3)
    spanDir[int(np.argmax(extent))] = 1.0
    return spanDir


def _orientChord(chordHat, chordDir=None):
    """
    Point the unit chord direction aft.

    With ``chordDir`` given, the sense that has a positive component along it
    is taken. Otherwise the chord points along +x, or +y if it has no x
    component, or +z if it has neither, so that the leading edge is the end
    with the smaller x coordinate (the aircraft convention).
    """
    if chordDir is not None:
        aft = _checkDirection("chordDir", chordDir)
        along = float(chordHat @ aft)
        if abs(along) <= 1e-8 * np.linalg.norm(aft):
            raise ValueError(
                f"chordDir {aft.tolist()} is perpendicular to the chord direction "
                f"{chordHat.tolist()} set by verticalDir and spanDir"
            )
        return -chordHat if along < 0.0 else chordHat
    for k in range(3):
        if abs(chordHat[k]) > 1e-8:
            return -chordHat if chordHat[k] < 0.0 else chordHat
    return chordHat


def deduceVMTAxis(
    X,
    verticalDir=(0.0, 0.0, -1.0),
    spanDir=None,
    chordFraction=0.5,
    chordDir=None,
    numStations=20,
    stationMode="endpoint",
    nodeMask=None,
    rootMask=None,
):
    r"""
    Deduce a beam axis from the nodal coordinates of a wing-like structure.

    The chord direction is :math:`\hat{c} = \hat{v} \times \hat{\eta}` with
    :math:`\hat{v}` the vertical direction and :math:`\hat{\eta}` the span
    direction (root to tip), oriented to point aft: along ``chordDir`` when
    given, else along global ``+x``, or ``+y`` or ``+z`` when the chord has
    no ``x`` component. The leading edge is hence the end of the chord with
    the smaller ``x`` coordinate, the aircraft convention; a model whose span
    runs along ``x`` needs ``chordDir`` when its flow does not run along
    ``+y``. Stations are spread between the inboard-most and
    outboard-most node along the span following ``numStations`` and
    ``stationMode``. At every station the nodes within half a station spacing
    along the span form the local section, and the axis vertex is placed at
    the station's span coordinate, at ``chordFraction`` of the section's
    chordwise extent measured from the leading edge, and at the mid-point of
    the section's extent along the vertical direction. A station bin without
    any node is widened until it contains one, so coarse meshes work at the
    cost of a local averaging of the taper. The axis always extends to the
    root and tip of the structure, so in ``"midpoint"`` mode (or with a
    single station) extra vertices are added at both ends.

    Parameters
    ----------
    X : array_like
        Nodal coordinates, shape ``(n, 3)``.
    verticalDir : array_like
        Vertical direction, default ``(0, 0, -1)``.
    spanDir : array_like, optional
        Span direction from root to tip. ``None`` (default) takes the global
        axis along which the nodes have the largest extent, ignoring the
        vertical direction, and points it away from the nodes in
        ``rootMask``. Give it explicitly for very high sweep or when the
        root cannot be told from the supports. Must not be parallel to
        ``verticalDir``.
    chordFraction : float
        Chordwise position of the axis as a fraction of the local chord from
        the leading edge, default ``0.5``. Values outside ``[0, 1]``
        extrapolate beyond the modelled section.
    chordDir : array_like, optional
        Aft direction, from the leading to the trailing edge, used only to
        choose the sense of the chord. Default: see above.
    numStations : int
        Number of stations, default 20.
    stationMode : {"endpoint", "midpoint"}
        Station placement rule, see :func:`computeVMT`.
    nodeMask : array_like of bool, optional
        Only nodes where the mask is True define the axis.
    rootMask : array_like of bool, optional
        Nodes at the root of the structure, typically those carrying support
        reactions. Used to orient a deduced ``spanDir``; ignored when
        ``spanDir`` is given.

    Returns
    -------
    axisPts : numpy.ndarray
        Axis vertices from root to tip, shape ``(npts, 3)``.
    stations : numpy.ndarray
        Arc length along ``axisPts`` of the station vertices, shape
        ``(numStations,)``. Pass both to :func:`computeVMT` to evaluate the
        loads exactly at the deduced vertices.
    spanDir : numpy.ndarray
        Unit span direction that was used.

    Raises
    ------
    ValueError
        On invalid input, a span direction parallel to the vertical
        direction, or nodes without any extent along the span.
    """
    X = _checkNodalArrays(X, nodeMask=nodeMask)
    try:
        chordFraction = float(chordFraction)
    except (TypeError, ValueError) as exc:
        raise ValueError(
            f"chordFraction must be a number, got {chordFraction!r}"
        ) from exc
    if not np.isfinite(chordFraction):
        raise ValueError(f"chordFraction must be finite, got {chordFraction!r}")

    vertHat = _checkDirection("verticalDir", verticalDir)
    if spanDir is None:
        spanHat = _deduceSpanDir(X, vertHat)
        if rootMask is not None:
            rootMask = np.asarray(rootMask, dtype=bool)
            if nodeMask is not None:
                rootMask = rootMask[np.asarray(nodeMask, dtype=bool)]
            if rootMask.shape != (X.shape[0],):
                raise ValueError(
                    f"rootMask must have shape ({X.shape[0]},), got {rootMask.shape}"
                )
            if rootMask.any():
                eta = X @ spanHat
                rootEta = eta[rootMask].mean()
                if abs(rootEta - eta.max()) < abs(rootEta - eta.min()):
                    spanHat = -spanHat
    else:
        spanHat = _checkDirection("spanDir", spanDir)
    chordCross = np.cross(vertHat, spanHat)
    if np.linalg.norm(chordCross) <= 1e-8 * np.linalg.norm(vertHat) * np.linalg.norm(
        spanHat
    ):
        raise ValueError(
            f"spanDir {spanHat.tolist()} is parallel to verticalDir "
            f"{vertHat.tolist()}; choose a span direction perpendicular to the "
            "vertical direction"
        )
    # Orthonormal section frame: span, chord (pointing aft) and depth (the
    # vertical direction with its span component removed)
    spanHat = spanHat / np.linalg.norm(spanHat)
    chordHat = _orientChord(chordCross / np.linalg.norm(chordCross), chordDir)
    depthHat = np.cross(spanHat, chordHat)

    eta = X @ spanHat
    chi = X @ chordHat
    zeta = X @ depthHat
    etaMin, etaMax = float(eta.min()), float(eta.max())
    spanLength = etaMax - etaMin
    if spanLength <= 1e-12 * max(1.0, float(np.abs(X).max())):
        raise ValueError(
            "all nodes have the same coordinate along spanDir; the structure has "
            "no span to deduce a beam axis from"
        )

    etaStations = etaMin + _makeStations(spanLength, numStations, None, stationMode)
    halfWidth = 0.5 * (
        float(np.diff(etaStations).min()) if etaStations.size > 1 else spanLength
    )
    # The axis always runs from the root to the tip of the structure
    tol = 1e-9 * spanLength
    etaVerts = list(etaStations)
    first = 0
    if etaStations[0] - etaMin > tol:
        etaVerts.insert(0, etaMin)
        first = 1
    if etaMax - etaStations[-1] > tol:
        etaVerts.append(etaMax)
    stationIdx = first + np.arange(etaStations.size)

    axisPts = np.empty((len(etaVerts), 3))
    for i, e in enumerate(etaVerts):
        width = halfWidth
        inBin = np.abs(eta - e) <= width
        while not inBin.any():
            width *= 2.0
            inBin = np.abs(eta - e) <= width
        chiMin, chiMax = chi[inBin].min(), chi[inBin].max()
        c = chiMin + chordFraction * (chiMax - chiMin)
        z = 0.5 * (zeta[inBin].min() + zeta[inBin].max())
        axisPts[i] = e * spanHat + c * chordHat + z * depthHat

    sAxis = _prepareAxis(axisPts)[4]
    return axisPts, sAxis[stationIdx], spanHat


# ---------------------------------------------------------------------------
# Pure-numpy VMT kernel
# ---------------------------------------------------------------------------
def computeVMT(
    X,
    F,
    axisPts,
    M=None,
    verticalDir=(0.0, 0.0, -1.0),
    numStations=20,
    stations=None,
    nodeMask=None,
    stationMode="endpoint",
    stationTol=1e-6,
):
    """
    Compute the resultant loads along a piecewise-linear beam axis.

    Parameters
    ----------
    X : array_like
        Nodal coordinates, shape ``(n, 3)``.
    F : array_like
        External nodal forces, shape ``(n, 3)``.
    axisPts : array_like
        Beam axis vertices from root to tip, shape ``(npts, 3)``, ``npts >= 2``.
        See :func:`deduceVMTAxis` to deduce one from the mesh.
    M : array_like, optional
        External nodal moments, shape ``(n, 3)``. Defaults to zero.
    verticalDir : array_like
        Vertical direction. Its component along the local axis tangent is
        removed on every segment. Default ``(0, 0, -1)``.
    numStations : int
        Number of stations when ``stations`` is not given. Default 20.
    stations : array_like, optional
        Explicit station arc lengths in ``[0, axisLength]``; overrides
        ``numStations`` and ``stationMode``.
    nodeMask : array_like of bool, optional
        Only nodes where the mask is True are summed.
    stationMode : {"endpoint", "midpoint"}
        ``"endpoint"`` spaces stations uniformly including the root and tip;
        ``"midpoint"`` places them at the centres of ``numStations`` equal bins.
    stationTol : float
        A node is outboard of a station when its arc length exceeds the
        station's by more than ``stationTol * scale``, with
        ``scale = max(axisLength, max|X|)``. Absorbs the ``float32`` round-off
        of coordinates stored in f5 files.

    Returns
    -------
    VMTResult
        One row per station, plus one extra row per interior axis vertex so
        that every kink is evaluated with the frame of both adjoining
        segments.

    Raises
    ------
    ValueError
        On inconsistent shapes, a degenerate axis, a vertical direction
        parallel to an axis segment, or non-finite input.
    """
    X, F, M = _checkNodalArrays(X, F, M, nodeMask)
    verticalDir = _checkDirection("verticalDir", verticalDir)
    starts, d, segLen, tangents, sAxis, cleanPts = _prepareAxis(axisPts)
    axisLength = float(sAxis[-1])
    numSeg = len(segLen)

    nodeS = _projectToPolyline(X, starts, d, segLen, sAxis)
    if X.shape[0] > 1 and np.ptp(nodeS) < 1e-6 * axisLength:
        warnings.warn(
            "all nodes project to the same point of the beam axis; check that the "
            "axis runs along the structure",
            stacklevel=2,
        )
    stationS = _makeStations(axisLength, numStations, stations, stationMode)
    tol = stationTol * max(axisLength, float(np.abs(X).max()))

    rows = []
    for j, (start, t) in enumerate(zip(starts, tangents, strict=True)):
        v, b = _localFrame(verticalDir, t, j)
        globalToLocal = np.array([t, b, v])
        s0, s1 = sAxis[j], sAxis[j + 1]
        # Stations inside the segment. The segment ends are evaluated as well:
        # always at a kink, and at the root and tip when a station lies there,
        # so that every kink gets one row per adjoining segment
        segmentS = list(stationS[(stationS > s0 + tol) & (stationS < s1 - tol)])
        if j > 0 or np.any(np.abs(stationS - s0) <= tol):
            segmentS.insert(0, s0)
        if j < numSeg - 1 or np.any(np.abs(stationS - s1) <= tol):
            segmentS.append(s1)
        for s in segmentS:
            xs = start + (s - s0) * t
            # Free body of every node projecting outboard of the station
            outboard = nodeS > s + tol
            Fk = F[outboard].sum(axis=0)
            Mk = M[outboard].sum(axis=0)
            Mk += np.cross(X[outboard] - xs, F[outboard]).sum(axis=0)
            rows.append(
                (s, j, globalToLocal @ Fk, globalToLocal @ Mk, Fk, Mk, xs, t, b, v)
            )

    columns = [np.array([row[k] for row in rows]) for k in range(10)]
    return VMTResult(
        s=columns[0],
        segment=columns[1].astype(np.intp),
        localForce=columns[2],
        localMoment=columns[3],
        force=columns[4],
        moment=columns[5],
        stationPoints=columns[6],
        tangent=columns[7],
        bendingAxis=columns[8],
        verticalAxis=columns[9],
        nodeS=nodeS,
        axisPoints=cleanPts,
        axisLength=axisLength,
        verticalDir=verticalDir / np.linalg.norm(verticalDir),
    )


# ---------------------------------------------------------------------------
# f5 front ends
# ---------------------------------------------------------------------------
def _loadCase(source, components, includeReactions):
    """Load a case and return its data, coordinates, loads and masks."""
    data = loadF5(source) if isinstance(source, str) else source
    X = _nodalCoordinates(data)
    F, M, reactionMask = _nodalLoads(data, includeReactions)
    elemMask, nodeMask = selectComponents(data, components)
    return data, X, F, M, reactionMask, elemMask, nodeMask


def _deduceAxisForCase(X, nodeMask, reactionMask, verticalDir, kwargs, **axisOptions):
    """Deduce the axis of a loaded case; the supports mark the root."""
    return deduceVMTAxis(
        X,
        verticalDir=verticalDir,
        nodeMask=nodeMask,
        rootMask=reactionMask,
        stationMode=kwargs.get("stationMode", "endpoint"),
        **axisOptions,
    )


def computeVMTFromF5(
    source,
    axisPts=None,
    verticalDir=(0.0, 0.0, -1.0),
    numStations=20,
    components=None,
    includeReactions=None,
    spanDir=None,
    chordFraction=0.5,
    chordDir=None,
    **kwargs,
):
    """
    Compute the resultant loads along a beam axis from a TACS f5 file.

    Parameters
    ----------
    source : str or F5Data
        Path of an f5 file, or data already read with :func:`loadF5`.
    axisPts : array_like, optional
        Beam axis vertices from root to tip, shape ``(npts, 3)``. ``None``
        (default) deduces the axis from the selected nodes with
        :func:`deduceVMTAxis` and places the stations at its vertices unless
        ``stations`` is given.
    verticalDir : array_like
        Vertical direction, default ``(0, 0, -1)``.
    numStations : int
        Number of stations, default 20.
    components : None, str, int or sequence
        Components whose nodes are summed, see :func:`selectComponents`.
    includeReactions : bool or None
        Whether to add support reactions: ``True`` requires them, ``False``
        ignores them and ``None`` (default) adds them when present.
    spanDir, chordFraction, chordDir
        Passed to :func:`deduceVMTAxis` when ``axisPts`` is ``None``.
    **kwargs
        Passed to :func:`computeVMT` (``stations``, ``stationMode``,
        ``stationTol``).

    Returns
    -------
    VMTResult
    """
    data, X, F, M, reactionMask, elemMask, nodeMask = _loadCase(
        source, components, includeReactions
    )
    if axisPts is None:
        axisPts, stations, _ = _deduceAxisForCase(
            X,
            nodeMask,
            reactionMask,
            verticalDir,
            kwargs,
            spanDir=spanDir,
            chordFraction=chordFraction,
            chordDir=chordDir,
            numStations=numStations,
        )
        kwargs.setdefault("stations", stations)
    result = computeVMT(
        X,
        F,
        axisPts,
        M=M,
        verticalDir=verticalDir,
        numStations=numStations,
        nodeMask=nodeMask,
        **kwargs,
    )
    return replace(result, includeReactions=reactionMask is not None, elemMask=elemMask)


def _caseNames(sources, names=None):
    """Return unique case names, defaulting to the f5 file names without extension."""
    if names is None:
        names = []
        for src in sources:
            fileName = src if isinstance(src, str) else src.fileName
            names.append(os.path.splitext(os.path.basename(fileName))[0])
    names = [str(name) for name in names]
    if len(names) != len(sources):
        raise ValueError(
            f"{len(names)} case names were given for {len(sources)} sources"
        )
    unique = []
    for name in names:
        candidate = name
        k = 2
        while candidate in unique:
            candidate = f"{name}_{k}"
            k += 1
        unique.append(candidate)
    return unique


def computeVMTCases(
    sources,
    axisPts=None,
    names=None,
    verticalDir=(0.0, 0.0, -1.0),
    numStations=20,
    components=None,
    includeReactions=None,
    spanDir=None,
    chordFraction=0.5,
    chordDir=None,
    **kwargs,
):
    """
    Compute the resultant loads for several load cases on the same beam axis.

    Parameters
    ----------
    sources : sequence of str or F5Data
        One f5 file (or loaded data set) per load case. Files are loaded one
        at a time.
    axisPts : array_like, optional
        Beam axis vertices from root to tip, shape ``(npts, 3)``. ``None``
        (default) deduces the axis from the first case with
        :func:`deduceVMTAxis`; all cases share the same model and therefore
        the same axis and stations.
    names : sequence of str, optional
        Case names; default to the file names without extension. Duplicates
        get a numeric suffix.
    verticalDir, numStations, components, includeReactions, spanDir, chordFraction, chordDir, **kwargs
        Passed to :func:`computeVMTFromF5`.

    Returns
    -------
    dict
        ``{caseName: VMTResult}`` in the order of ``sources``.
    """
    sources = list(sources)
    if not sources:
        raise ValueError("at least one f5 source is required")
    names = _caseNames(sources, names)
    if axisPts is None:
        data, X, _, _, reactionMask, _, nodeMask = _loadCase(
            sources[0], components, includeReactions
        )
        sources[0] = data
        axisPts, stations, _ = _deduceAxisForCase(
            X,
            nodeMask,
            reactionMask,
            verticalDir,
            kwargs,
            spanDir=spanDir,
            chordFraction=chordFraction,
            chordDir=chordDir,
            numStations=numStations,
        )
        kwargs.setdefault("stations", stations)
    return {
        name: computeVMTFromF5(
            source,
            axisPts,
            verticalDir=verticalDir,
            numStations=numStations,
            components=components,
            includeReactions=includeReactions,
            **kwargs,
        )
        for name, source in zip(names, sources, strict=True)
    }


# ---------------------------------------------------------------------------
# Unit conversion
# ---------------------------------------------------------------------------
def scaleVMTResult(result, forceScale=1.0, lengthScale=1.0):
    """
    Return a copy of ``result`` with all forces and lengths multiplied by constants.

    This is a plain unit conversion of the numbers: forces are multiplied by
    ``forceScale``, lengths (``s``, ``nodeS``, ``stationPoints``,
    ``axisPoints``, ``axisLength``) by ``lengthScale`` and moments by their
    product. For example a model in N and m is converted to kN and mm with
    ``forceScale=1e-3`` and ``lengthScale=1e3``. The accumulated length
    factor is recorded in ``lengthScale`` on the result, so that
    :func:`plotVMT` draws the mesh in the same unit.

    Parameters
    ----------
    result : VMTResult
    forceScale : float
        Multiplier applied to every force, must be positive.
    lengthScale : float
        Multiplier applied to every length, must be positive.

    Returns
    -------
    VMTResult
        The same object when both factors are ``1``, otherwise a scaled copy.

    Raises
    ------
    ValueError
        If a scale factor is not a positive finite number.
    """
    forceScale = _checkScale("forceScale", forceScale)
    lengthScale = _checkScale("lengthScale", lengthScale)
    if forceScale == 1.0 and lengthScale == 1.0:
        return result
    momentScale = forceScale * lengthScale
    return replace(
        result,
        s=result.s * lengthScale,
        localForce=result.localForce * forceScale,
        localMoment=result.localMoment * momentScale,
        force=result.force * forceScale,
        moment=result.moment * momentScale,
        stationPoints=result.stationPoints * lengthScale,
        nodeS=result.nodeS * lengthScale,
        axisPoints=result.axisPoints * lengthScale,
        axisLength=result.axisLength * lengthScale,
        lengthScale=result.lengthScale * lengthScale,
    )


# ---------------------------------------------------------------------------
# Envelopes over several load cases
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class VMTEnvelope:
    """
    Row-wise minimum and maximum of V, M and T over several load cases.

    Attributes
    ----------
    s : numpy.ndarray
        Arc lengths shared by all cases, shape ``(N,)``.
    caseNames : tuple of str
        Names of the load cases in the order they were given.
    Vmin, Vmax, Mmin, Mmax, Tmin, Tmax : numpy.ndarray
        Envelope values at every row.
    VminCase, VmaxCase, MminCase, MmaxCase, TminCase, TmaxCase : numpy.ndarray
        Name of the case that governs each envelope value.
    axisPoints : numpy.ndarray
        Beam axis vertices of the first case.
    axisLength : float
        Arc length of the beam axis.
    """

    s: np.ndarray
    caseNames: tuple
    Vmin: np.ndarray
    Vmax: np.ndarray
    Mmin: np.ndarray
    Mmax: np.ndarray
    Tmin: np.ndarray
    Tmax: np.ndarray
    VminCase: np.ndarray
    VmaxCase: np.ndarray
    MminCase: np.ndarray
    MmaxCase: np.ndarray
    TminCase: np.ndarray
    TmaxCase: np.ndarray
    axisPoints: np.ndarray
    axisLength: float

    def asDict(self):
        """Return the row arrays as a dict keyed by CSV column name."""
        skipped = ("caseNames", "axisPoints", "axisLength")
        return {
            f.name: getattr(self, f.name) for f in fields(self) if f.name not in skipped
        }


def _asCaseDict(results):
    """Accept a dict, a sequence or a single result and return an ordered dict."""
    if isinstance(results, VMTResult):
        return {"case 1": results}
    if isinstance(results, dict):
        cases = dict(results)
    else:
        cases = {f"case {i + 1}": res for i, res in enumerate(results)}
    if not cases:
        raise ValueError("at least one VMTResult is required")
    return cases


def computeEnvelope(results):
    """
    Compute the row-wise min/max envelope of several results.

    Parameters
    ----------
    results : dict or sequence of VMTResult
        Results computed on the same axis with the same stations, e.g. from
        :func:`computeVMTCases`.

    Returns
    -------
    VMTEnvelope

    Raises
    ------
    ValueError
        If the results do not share the same stations.
    """
    cases = _asCaseDict(results)
    names = tuple(cases.keys())
    first = next(iter(cases.values()))
    for name, res in cases.items():
        if res.s.shape != first.s.shape or not np.allclose(res.s, first.s):
            raise ValueError(
                f"case '{name}' has different stations from case '{names[0]}'; "
                "compute all cases with the same axis and station settings"
            )
    nameArray = np.array(names, dtype=object)
    values = {}
    for key in _DIAGRAM_KEYS:
        stack = np.vstack([getattr(res, key) for res in cases.values()])  # (ncase, N)
        values[f"{key}min"] = stack.min(axis=0)
        values[f"{key}max"] = stack.max(axis=0)
        values[f"{key}minCase"] = nameArray[np.argmin(stack, axis=0)]
        values[f"{key}maxCase"] = nameArray[np.argmax(stack, axis=0)]
    return VMTEnvelope(
        s=first.s.copy(),
        caseNames=names,
        axisPoints=first.axisPoints,
        axisLength=first.axisLength,
        **values,
    )


# ---------------------------------------------------------------------------
# CSV output
# ---------------------------------------------------------------------------
def _writeCsv(fileName, table, meta):
    """Write a dict of equal-length columns as CSV with ``#`` metadata lines."""
    with open(fileName, "w", newline="") as fp:
        fp.write("# tacs.postprocess.vmt\n")
        for key, value in meta.items():
            fp.write(f"# {key}={value}\n")
        writer = csv.writer(fp, lineterminator="\n")
        writer.writerow(table)
        for row in zip(*table.values(), strict=True):
            writer.writerow(
                [f"{v:.12e}" if isinstance(v, (float, np.floating)) else v for v in row]
            )


def writeVMTCsv(result, fileName, metadata=None):
    """
    Write the rows of a result to a CSV file.

    The file starts with ``#``-prefixed metadata lines, followed by a header
    row and one row per station. The columns are ``s, V, M, T``, the other
    three local components ``axialForce, inPlaneShear, inPlaneMoment``, the
    global force ``Fx, Fy, Fz`` and moment ``Mx, My, Mz``, the station point
    ``x, y, z``, the local frame ``tx, ty, tz, bx, by, bz, vx, vy, vz`` and
    the axis ``segment``. It can be read back with
    ``numpy.loadtxt(fileName, delimiter=",", comments="#", skiprows=<number
    of leading # lines> + 1)``.

    Parameters
    ----------
    result : VMTResult
    fileName : str
    metadata : dict, optional
        Extra ``key=value`` pairs written to the metadata lines.
    """
    meta = {
        "axisPoints": result.axisPoints.tolist(),
        "axisLength": result.axisLength,
        "verticalDir": result.verticalDir.tolist(),
        "includeReactions": result.includeReactions,
        "lengthScale": result.lengthScale,
    }
    if metadata:
        meta.update(metadata)
    _writeCsv(fileName, result.asDict(), meta)


def writeVMTEnvelopeCsv(envelope, fileName, metadata=None):
    """
    Write an envelope to a CSV file.

    Columns are ``s, Vmin, Vmax, Mmin, Mmax, Tmin, Tmax`` followed by the
    governing case name of each envelope value. Because of the text columns,
    read it back with pandas (``comment="#"``) or with
    ``numpy.genfromtxt(..., delimiter=",", names=True, dtype=None,
    skip_header=<number of leading # lines>, encoding=None)``.

    Parameters
    ----------
    envelope : VMTEnvelope
    fileName : str
    metadata : dict, optional
        Extra ``key=value`` pairs written to the metadata lines.
    """
    meta = {
        "cases": list(envelope.caseNames),
        "axisPoints": envelope.axisPoints.tolist(),
        "axisLength": envelope.axisLength,
    }
    if metadata:
        meta.update(metadata)
    _writeCsv(fileName, envelope.asDict(), meta)
