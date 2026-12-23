"""
Figures for :mod:`tacs.postprocess.vmt` results.

:func:`plotVMT` draws one figure: the planform silhouette of the model
projected along the vertical direction with the beam axis coloured by arc
length, above the shear force, bending moment and torque diagrams whose
markers share that colour ramp. Given several results it draws their
min/max envelope instead. :func:`plotVMTReport` writes a multi-page PDF
with the envelope followed by one page per case. matplotlib is imported only
when a figure is requested; install it with ``pip install tacs[postprocess]``.
"""

import warnings
from dataclasses import dataclass

import numpy as np

from .f5 import (
    _LINE_LAYOUTS,
    _QUAD_LAYOUTS,
    _SOLID_LAYOUTS,
    _TRI_LAYOUTS,
    _elementNodeCounts,
    _nodalCoordinates,
)
from .vmt import VMTResult, _asCaseDict, computeEnvelope

_DIAGRAM_LABELS = (
    ("V", r"Shear $V = \mathbf{F}\cdot\hat{v}$"),
    ("M", r"Bending $M = \mathbf{Mom}\cdot\hat{b}$"),
    ("T", r"Torque $T = \mathbf{Mom}\cdot\hat{t}$"),
)
_FACE_COLOR = "0.85"
_LINE_COLOR = "0.45"
_BAND_COLOR = "0.55"
_MAX_CASE_LINES = 10


# ---------------------------------------------------------------------------
# Planform silhouette
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class _Silhouette:
    """
    Planform geometry projected along the vertical direction.

    ``quads`` and ``tris`` hold the corner polygons of the shell elements,
    ``(m, 4, 2)`` and ``(m, 3, 2)``; ``lines`` the segments of line (beam)
    elements, ``(k, 2, 2)``; ``axisXY``, ``stationXY`` and ``stationDirXY``
    the projected axis vertices, station points and station tangents.
    """

    quads: np.ndarray
    tris: np.ndarray
    lines: np.ndarray
    axisXY: np.ndarray
    stationXY: np.ndarray
    stationDirXY: np.ndarray


def _projectionBasis(axisPts, verticalDir):
    """
    Return the in-plane basis ``(e1, e2)`` of the plane normal to ``verticalDir``.

    ``e1`` follows the root-to-tip direction of the axis and ``e2`` is the
    screen-up direction for a viewer looking along ``verticalDir``, so the
    default ``(0, 0, -1)`` gives the usual top view with ``x`` right, ``y`` up.
    """
    vHat = np.asarray(verticalDir, dtype=np.float64)
    vHat = vHat / np.linalg.norm(vHat)
    span = axisPts[-1] - axisPts[0]
    e1 = span - np.dot(span, vHat) * vHat
    if np.linalg.norm(e1) <= 1e-8 * max(np.linalg.norm(span), 1.0):
        # Axis parallel to the vertical direction: use any perpendicular
        trial = np.zeros(3)
        trial[np.argmin(np.abs(vHat))] = 1.0
        e1 = np.cross(vHat, trial)
    e1 = e1 / np.linalg.norm(e1)
    # Screen-up direction for a viewer looking along vHat (e1 x e2 points
    # back towards the viewer)
    e2 = np.cross(e1, vHat)
    return e1, e2


def _cornerOffsets(layout, numNodes):
    """Return the connectivity slots of an element's corner nodes in polygon order."""
    if layout in _TRI_LAYOUTS:
        return np.array([0, 1, 2], dtype=np.intp)
    if layout in _QUAD_LAYOUTS:
        p = int(round(np.sqrt(numNodes)))
        return np.array([0, p - 1, p * p - 1, p * (p - 1)], dtype=np.intp)
    raise ValueError(f"layout {layout} has no polygon representation")


def _buildSilhouette(result, data=None):
    """
    Project the model onto the plane normal to the result's vertical direction.

    The elements in ``result.elemMask`` (all of them when it is ``None``) are
    drawn in the length unit of the result, i.e. the mesh coordinates are
    multiplied by ``result.lengthScale``. Point, RBE and solid layouts are
    never drawn. Without ``data`` only the axis and the stations are
    projected.
    """
    axisPts = result.axisPoints
    e1, e2 = _projectionBasis(axisPts, result.verticalDir)
    origin = axisPts[0]
    basis = np.column_stack([e1, e2])

    quads = []
    tris = []
    lines = []
    if data is not None:
        X = result.lengthScale * _nodalCoordinates(data)
        xy = (X - origin) @ basis
        elemMask = result.elemMask
        if elemMask is None:
            elemMask = np.ones(data.numElements, dtype=bool)
        elemMask = np.asarray(elemMask, dtype=bool)
        counts = _elementNodeCounts(data)
        solidSeen = False
        for layout in np.unique(data.ltypes[elemMask]):
            layout = int(layout)
            elems = np.flatnonzero(elemMask & (data.ltypes == layout))
            if layout in _SOLID_LAYOUTS:
                solidSeen = True
                continue
            if layout not in _TRI_LAYOUTS + _QUAD_LAYOUTS + _LINE_LAYOUTS:
                continue
            numNodes = int(counts[elems[0]])
            if layout in _LINE_LAYOUTS:
                slots = data.ptr[elems][:, None] + np.arange(numNodes)[None, :]
                pts = xy[data.conn[slots]]  # (m, numNodes, 2)
                segs = np.stack([pts[:, :-1, :], pts[:, 1:, :]], axis=2)
                lines.append(segs.reshape(-1, 2, 2))
                continue
            offsets = _cornerOffsets(layout, numNodes)
            slots = data.ptr[elems][:, None] + offsets[None, :]
            polys = xy[data.conn[slots]]
            if layout in _QUAD_LAYOUTS:
                quads.append(polys)
            else:
                tris.append(polys)
        if solidSeen:
            warnings.warn(
                "solid elements are not drawn in the planform silhouette",
                stacklevel=2,
            )

    def stack(parts, k):
        return np.concatenate(parts, axis=0) if parts else np.zeros((0, k, 2))

    return _Silhouette(
        quads=stack(quads, 4),
        tris=stack(tris, 3),
        lines=stack(lines, 2),
        axisXY=(axisPts - origin) @ basis,
        stationXY=(result.stationPoints - origin) @ basis,
        stationDirXY=result.tangent @ basis,
    )


# ---------------------------------------------------------------------------
# Figure helpers
# ---------------------------------------------------------------------------
def _importPyplot():
    """Import matplotlib lazily with an installation hint on failure."""
    try:
        import matplotlib.pyplot as plt
    except ImportError as exc:  # pragma: no cover - depends on environment
        raise ImportError(
            "plotting requires matplotlib; install it with 'pip install tacs[postprocess]'"
        ) from exc
    return plt


def _unitSuffix(unit, sep=" "):
    """Return ``"[unit]"`` preceded by ``sep`` for an axis label, or ``""`` without a unit."""
    return f"{sep}[{unit}]" if unit else ""


def _diagramLabels(forceUnit=None, lengthUnit=None):
    """Return ``_DIAGRAM_LABELS`` with the unit of every quantity appended."""
    momentUnit = f"{forceUnit}·{lengthUnit}" if forceUnit and lengthUnit else None
    units = (forceUnit, momentUnit, momentUnit)
    # The unit goes on a second line so the long y labels fit the panel height
    return tuple(
        (key, label + _unitSuffix(unit, sep="\n"))
        for (key, label), unit in zip(_DIAGRAM_LABELS, units, strict=True)
    )


def _startFigure(result, data, figsize, title, forceUnit, lengthUnit):
    """Create the figure, draw the planform panel and return the figure and axes."""
    from matplotlib.cm import ScalarMappable
    from matplotlib.collections import LineCollection, PolyCollection
    from matplotlib.colors import Normalize
    from matplotlib.gridspec import GridSpec

    plt = _importPyplot()
    silhouette = _buildSilhouette(result, data)
    arcCmap = plt.get_cmap("viridis")
    arcNorm = Normalize(vmin=0.0, vmax=result.axisLength)

    fig = plt.figure(figsize=figsize)
    gs = GridSpec(4, 1, height_ratios=[2.2, 1.0, 1.0, 1.0], hspace=0.35, figure=fig)
    axPlan = fig.add_subplot(gs[0])
    axV = fig.add_subplot(gs[1])
    axM = fig.add_subplot(gs[2], sharex=axV)
    axT = fig.add_subplot(gs[3], sharex=axV)
    for ax, (_, label) in zip(
        (axV, axM, axT), _diagramLabels(forceUnit, lengthUnit), strict=True
    ):
        ax.axhline(0.0, color="0.6", linewidth=0.8)
        ax.set_ylabel(label)
        ax.grid(True, alpha=0.3)
    axT.set_xlabel("arc length along beam axis, s" + _unitSuffix(lengthUnit))
    axV.set_xlim(0.0, result.axisLength)

    # The mesh is rasterised: a large model would otherwise be written to a
    # PDF as one vector polygon per element on every page
    for polys in (silhouette.quads, silhouette.tris):
        if polys.shape[0] > 0:
            axPlan.add_collection(
                PolyCollection(
                    polys,
                    facecolors=_FACE_COLOR,
                    edgecolors="none",
                    zorder=1,
                    rasterized=True,
                )
            )
    if silhouette.lines.shape[0] > 0:
        axPlan.add_collection(
            LineCollection(
                silhouette.lines,
                colors=_LINE_COLOR,
                linewidths=0.8,
                zorder=2,
                rasterized=True,
            )
        )

    # Beam axis drawn as short segments coloured by arc length. The
    # projection is linear, so the projected vertices can be interpolated
    sAxis = np.concatenate(
        [[0.0], np.cumsum(np.linalg.norm(np.diff(result.axisPoints, axis=0), axis=1))]
    )
    sDense = np.union1d(np.linspace(0.0, result.axisLength, 256), sAxis)
    denseXY = np.column_stack(
        [np.interp(sDense, sAxis, silhouette.axisXY[:, k]) for k in range(2)]
    )
    axisLine = LineCollection(
        np.stack([denseXY[:-1], denseXY[1:]], axis=1),
        cmap=arcCmap,
        norm=arcNorm,
        linewidths=3.0,
        capstyle="round",
        zorder=5,
    )
    axisLine.set_array(0.5 * (sDense[:-1] + sDense[1:]))
    axPlan.add_collection(axisLine)
    axPlan.plot(
        silhouette.axisXY[:, 0],
        silhouette.axisXY[:, 1],
        "o",
        markersize=5,
        markerfacecolor="white",
        markeredgecolor="0.25",
        markeredgewidth=0.8,
        zorder=6,
    )

    # Station tick marks perpendicular to the projected axis tangent
    extent = np.ptp(silhouette.axisXY, axis=0).max()
    allPts = np.concatenate(
        [
            silhouette.quads.reshape(-1, 2),
            silhouette.tris.reshape(-1, 2),
            silhouette.lines.reshape(-1, 2),
        ]
    )
    if allPts.shape[0]:
        extent = max(extent, np.ptp(allPts, axis=0).max())
    tickLen = 0.02 * extent if extent > 0 else 1.0
    ticks = []
    for xy, dxy in zip(silhouette.stationXY, silhouette.stationDirXY, strict=True):
        norm = np.linalg.norm(dxy)
        perp = np.array([-dxy[1], dxy[0]]) / norm if norm > 0 else np.array([0.0, 1.0])
        ticks.append([xy - tickLen * perp, xy + tickLen * perp])
    axPlan.add_collection(
        LineCollection(
            np.array(ticks), colors=arcCmap(arcNorm(result.s)), linewidths=1.2, zorder=4
        )
    )
    axPlan.autoscale_view()
    axPlan.set_aspect("equal", adjustable="datalim")
    axPlan.set_xlabel("in-plane coordinate along axis" + _unitSuffix(lengthUnit))
    axPlan.set_ylabel("in-plane coordinate" + _unitSuffix(lengthUnit))
    axPlan.set_title(
        title
        if title is not None
        else "Planform projected along the vertical direction"
    )
    fig.colorbar(
        ScalarMappable(norm=arcNorm, cmap=arcCmap),
        ax=axPlan,
        fraction=0.04,
        pad=0.02,
        label="beam axis arc length, s" + _unitSuffix(lengthUnit),
    )
    return fig, (axPlan, axV, axM, axT), arcCmap, arcNorm


def _drawCase(axes, result, arcCmap, arcNorm):
    """Draw V, M and T of one result with arc-length coloured markers."""
    for ax, key in zip(axes[1:], ("V", "M", "T"), strict=True):
        values = getattr(result, key)
        ax.plot(result.s, values, "-", color="0.35", linewidth=1.2, zorder=2)
        ax.scatter(
            result.s,
            values,
            c=result.s,
            cmap=arcCmap,
            norm=arcNorm,
            s=36,
            edgecolors="white",
            linewidths=0.6,
            zorder=3,
        )


def _drawEnvelope(axes, cases):
    """Draw the envelope band of several results with their individual lines."""
    plt = _importPyplot()
    envelope = computeEnvelope(cases)
    numCases = len(cases)
    if numCases <= _MAX_CASE_LINES:
        caseColors = plt.get_cmap("tab10")(np.arange(numCases) % 10)
    else:
        caseColors = [(0.5, 0.5, 0.5, 0.6)] * numCases
    for ax, key in zip(axes[1:], ("V", "M", "T"), strict=True):
        lo = getattr(envelope, f"{key}min")
        hi = getattr(envelope, f"{key}max")
        ax.fill_between(
            envelope.s,
            lo,
            hi,
            color=_BAND_COLOR,
            alpha=0.25,
            linewidth=0,
            zorder=1,
            label="envelope (min/max)" if key == "V" else None,
        )
        ax.plot(envelope.s, lo, "-", color=_BAND_COLOR, linewidth=1.6, zorder=2)
        ax.plot(envelope.s, hi, "-", color=_BAND_COLOR, linewidth=1.6, zorder=2)
        for (name, res), color in zip(cases.items(), caseColors, strict=True):
            ax.plot(
                res.s,
                getattr(res, key),
                "-",
                color=color,
                linewidth=1.0,
                zorder=3,
                label=name if key == "V" and numCases <= _MAX_CASE_LINES else None,
            )
    axes[1].legend(loc="best", fontsize="x-small", ncol=2 if numCases > 4 else 1)


def _finishFigure(fig, fileName, show):
    """Save and/or show the figure."""
    if fileName is not None:
        fig.savefig(fileName, dpi=150, bbox_inches="tight")
    if show:  # pragma: no cover - interactive
        _importPyplot().show()


# ---------------------------------------------------------------------------
# Public plotting functions
# ---------------------------------------------------------------------------
def plotVMT(
    results,
    data=None,
    fileName=None,
    show=False,
    figsize=(8.0, 10.0),
    title=None,
    forceUnit=None,
    lengthUnit=None,
):
    """
    Plot the planform silhouette with the beam axis, and V, M, T below it.

    For a single result the beam axis in the planform panel and the station
    markers in the three diagrams share one sequential colour ramp over the
    arc length ``s``, so a point in a diagram can be traced back to its
    physical location on the axis. For several results each diagram shows
    their min/max envelope as a shaded band with its bounding curves, and the
    individual cases as thin lines with a legend (up to 10 cases; beyond that
    the cases are drawn in grey without a legend).

    The figure is drawn in the units of the results: convert them first with
    :func:`scaleVMTResult` and label the axes with ``forceUnit`` and
    ``lengthUnit``. The vertical direction and the element selection of the
    result are used for the planform projection. See the module
    documentation of :mod:`tacs.postprocess.vmt` for the sign convention.

    Parameters
    ----------
    results : VMTResult, dict or sequence of VMTResult
        One result, or several results of :func:`computeVMTCases`
        (``{name: result}``) computed on the same axis and stations.
    data : F5Data, optional
        Model whose elements are drawn in the planform panel. Without it only
        the beam axis and stations are drawn.
    fileName : str, optional
        If given, the figure is saved to this path (any format matplotlib
        supports, e.g. ``.pdf`` or ``.png``).
    show : bool
        Call ``matplotlib.pyplot.show()`` before returning.
    figsize : tuple of float
        Figure size in inches.
    title : str, optional
        Figure title.
    forceUnit, lengthUnit : str, optional
        Unit labels appended to the axis labels, e.g. ``"N"`` and ``"m"`` or
        ``"lbf"`` and ``"in"``. The moment and torque axes are labelled
        ``forceUnit·lengthUnit`` and only get a unit when both are given.

    Returns
    -------
    fig : matplotlib.figure.Figure
    axes : tuple of matplotlib.axes.Axes
        ``(planform, shear, moment, torque)`` axes. Restyle them as needed.

    Raises
    ------
    ImportError
        If matplotlib is not installed.
    """
    cases = _asCaseDict(results)
    first = next(iter(cases.values()))
    fig, axes, arcCmap, arcNorm = _startFigure(
        first, data, figsize, title, forceUnit, lengthUnit
    )
    if isinstance(results, VMTResult):
        _drawCase(axes, first, arcCmap, arcNorm)
    else:
        _drawEnvelope(axes, cases)
    _finishFigure(fig, fileName, show)
    return fig, axes


def plotVMTReport(
    results,
    fileName,
    data=None,
    figsize=(8.0, 10.0),
    title=None,
    forceUnit=None,
    lengthUnit=None,
):
    """
    Write a multi-page PDF with the envelope followed by one page per case.

    Parameters
    ----------
    results : dict or sequence of VMTResult
        Results of :func:`computeVMTCases`.
    fileName : str
        Output ``.pdf`` path.
    data, figsize, forceUnit, lengthUnit
        As in :func:`plotVMT`.
    title : str, optional
        Prefix for the page titles.

    Returns
    -------
    int
        Number of pages written (``len(results) + 1`` when there are several
        cases, ``1`` for a single case).
    """
    from matplotlib.backends.backend_pdf import PdfPages

    plt = _importPyplot()
    cases = _asCaseDict(results)
    prefix = f"{title}: " if title else ""
    pages = 0
    with PdfPages(fileName) as pdf:
        if len(cases) > 1:
            fig, _ = plotVMT(
                cases,
                data,
                figsize=figsize,
                title=f"{prefix}envelope of {len(cases)} load cases",
                forceUnit=forceUnit,
                lengthUnit=lengthUnit,
            )
            pdf.savefig(fig, bbox_inches="tight")
            plt.close(fig)
            pages += 1
        for name, res in cases.items():
            fig, _ = plotVMT(
                res,
                data,
                figsize=figsize,
                title=f"{prefix}{name}",
                forceUnit=forceUnit,
                lengthUnit=lengthUnit,
            )
            pdf.savefig(fig, bbox_inches="tight")
            plt.close(fig)
            pages += 1
    return pages
