"""
Command-line interface of :mod:`tacs.postprocess.vmt`.

Run ``python -m tacs.postprocess --help`` for the options.
"""

import argparse
import os
import sys

import numpy as np

from .f5 import listComponents, loadF5
from .plotting import _importPyplot, plotVMT, plotVMTReport
from .vmt import (
    _caseNames,
    _checkScale,
    _deduceAxisForCase,
    _loadCase,
    computeEnvelope,
    computeVMTCases,
    scaleVMTResult,
    writeVMTCsv,
    writeVMTEnvelopeCsv,
)


def _positiveFloat(text):
    """Parse an argparse value as a strictly positive, finite float."""
    try:
        return _checkScale("scale factor", text)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(str(exc)) from exc


def _finiteFloat(text):
    """Parse an argparse value as a finite float."""
    try:
        value = float(text)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(f"expected a number, got {text!r}") from exc
    if not np.isfinite(value):
        raise argparse.ArgumentTypeError(f"expected a finite number, got {text!r}")
    return value


def buildParser():
    """Return the argparse parser of the command-line interface."""
    parser = argparse.ArgumentParser(
        prog="python -m tacs.postprocess",
        description=(
            "Compute shear (V), bending moment (M) and torque (T) diagrams along "
            "a piecewise-linear beam axis from the nodal loads in TACS f5 files. "
            "Several f5 files are treated as load cases on the same model and "
            "also produce a min/max envelope."
        ),
    )
    parser.add_argument(
        "f5Files", nargs="+", metavar="F5FILE", help="TACS .f5 solution file(s)"
    )
    parser.add_argument(
        "--axis",
        type=float,
        nargs="+",
        metavar="COORD",
        help=(
            "beam axis vertices from root to tip as a flat list of x y z triplets "
            "(at least two points), e.g. --axis 0 0 0  0 10 0 (default: deduce "
            "the axis from the mesh, see --span-dir and --chord-fraction)"
        ),
    )
    parser.add_argument(
        "--vertical-dir",
        type=float,
        nargs=3,
        default=[0.0, 0.0, -1.0],
        metavar=("X", "Y", "Z"),
        help="vertical direction; shear is positive along it (default: 0 0 -1)",
    )
    parser.add_argument(
        "--span-dir",
        type=float,
        nargs=3,
        metavar=("X", "Y", "Z"),
        help=(
            "span direction from root to tip used to deduce the beam axis when "
            "--axis is not given (default: the global axis with the largest "
            "extent of the mesh, pointing away from the supports)"
        ),
    )
    parser.add_argument(
        "--chord-fraction",
        type=_finiteFloat,
        default=0.5,
        metavar="FRACTION",
        help=(
            "chordwise position of the deduced beam axis as a fraction of the "
            "local chord from the leading edge; ignored with --axis (default 0.5)"
        ),
    )
    parser.add_argument(
        "--chord-dir",
        type=float,
        nargs=3,
        metavar=("X", "Y", "Z"),
        help=(
            "aft direction, leading to trailing edge, fixing which end of the "
            "chord --chord-fraction counts from when the beam axis is deduced "
            "(default: +x, or +y when the chord has no x component)"
        ),
    )
    parser.add_argument(
        "--num-stations", type=int, default=20, help="number of stations (default 20)"
    )
    parser.add_argument(
        "--station-mode",
        choices=("endpoint", "midpoint"),
        default="endpoint",
        help="station placement rule (default endpoint)",
    )
    parser.add_argument(
        "--components",
        nargs="+",
        metavar="NAME",
        help="component names, glob patterns, substrings or ids to include (default: all)",
    )
    parser.add_argument(
        "--no-reactions",
        action="store_true",
        help=(
            "sum applied loads only, ignore support reactions; loads applied at "
            "constrained nodes are not in the f5 file and are left out"
        ),
    )
    parser.add_argument(
        "--output",
        metavar="FILE",
        help=(
            "save the figure(s) to this file. A .pdf becomes a multi-page report "
            "(envelope first, then one page per case); any other extension writes "
            "one file per case plus an '_envelope' file when there are several"
        ),
    )
    parser.add_argument(
        "--csv",
        metavar="CSV",
        help=(
            "write station results to this file; with several cases one file per "
            "case plus an '_envelope' file are written"
        ),
    )
    parser.add_argument("--show", action="store_true", help="display the figure")
    parser.add_argument(
        "--force-unit",
        metavar="UNIT",
        help=(
            "force unit written in the plot axis labels, e.g. N or lbf; moments "
            "are labelled UNIT·LENGTH when --length-unit is also given"
        ),
    )
    parser.add_argument(
        "--length-unit",
        metavar="UNIT",
        help="length unit written in the plot axis labels, e.g. m or in",
    )
    parser.add_argument(
        "--force-scale",
        type=_positiveFloat,
        default=1.0,
        metavar="FACTOR",
        help=(
            "multiply every force by FACTOR (moments scale with it) to convert "
            "the units of all output, e.g. 0.001 for N to kN (default 1)"
        ),
    )
    parser.add_argument(
        "--length-scale",
        type=_positiveFloat,
        default=1.0,
        metavar="FACTOR",
        help=(
            "multiply every length by FACTOR (moments and the planform scale "
            "with it) to convert the units of all output, e.g. 39.3701 for m to "
            "in (default 1)"
        ),
    )
    parser.add_argument(
        "--list-components",
        action="store_true",
        help="list the components in the first file and exit",
    )
    return parser


def _parseComponents(tokens):
    if tokens is None:
        return None
    return [int(tok) if tok.lstrip("-").isdigit() else tok for tok in tokens]


def _parseAxis(coords):
    """Return the ``(npts, 3)`` axis of the ``--axis`` option, or ``None``."""
    if coords is None:
        return None
    if len(coords) % 3 != 0 or len(coords) < 6:
        raise ValueError(
            "--axis expects a flat list of x y z triplets with at least two points"
        )
    return np.asarray(coords, dtype=np.float64).reshape(-1, 3)


def _resolveAxis(data, components, args, meta):
    """
    Return the beam axis and stations: from ``--axis``, or deduced from the mesh.

    A deduced axis is reported on stdout and in ``meta`` together with the
    span direction that was used.
    """
    axisPts = _parseAxis(args.axis)
    if axisPts is not None:
        return axisPts, None
    _, X, _, _, reactionMask, _, nodeMask = _loadCase(
        data, components, False if args.no_reactions else None
    )
    axisPts, stations, spanDir = _deduceAxisForCase(
        X,
        nodeMask,
        reactionMask,
        args.vertical_dir,
        {"stationMode": args.station_mode},
        spanDir=args.span_dir,
        chordFraction=args.chord_fraction,
        chordDir=args.chord_dir,
        numStations=args.num_stations,
    )
    meta["spanDir"] = spanDir.tolist()
    meta["chordFraction"] = args.chord_fraction
    if args.chord_dir is not None:
        meta["chordDir"] = list(args.chord_dir)
    meta["axisPoints"] = axisPts.tolist()
    sys.stdout.write(
        f"deduced beam axis along span direction {spanDir.tolist()} with vertices "
        f"{np.array2string(axisPts, precision=4, separator=', ')}\n"
    )
    return axisPts, stations


def _withSuffix(fileName, suffix):
    stem, ext = os.path.splitext(fileName)
    return f"{stem}_{suffix}{ext}"


def _writeCsvFiles(results, envelope, fileName, meta):
    """Write one CSV per case and, with several cases, an envelope CSV."""
    if envelope is None:
        ((name, res),) = results.items()
        writeVMTCsv(res, fileName, metadata={"case": name, **meta})
        return
    for name, res in results.items():
        writeVMTCsv(res, _withSuffix(fileName, name), metadata={"case": name, **meta})
    writeVMTEnvelopeCsv(envelope, _withSuffix(fileName, "envelope"), metadata=meta)


def _writeFigures(results, data, args):
    """Write the report or the per-case figures, and show the figure if asked."""
    if args.output and not args.show:
        import matplotlib

        matplotlib.use("Agg")
    plt = _importPyplot()
    units = {"forceUnit": args.force_unit, "lengthUnit": args.length_unit}
    multi = len(results) > 1
    isPdf = bool(args.output) and args.output.lower().endswith(".pdf")
    if isPdf:
        plotVMTReport(results, args.output, data=data, **units)
    elif args.output and multi:
        for name, res in results.items():
            fig, _ = plotVMT(
                res, data, fileName=_withSuffix(args.output, name), title=name, **units
            )
            plt.close(fig)
        fig, _ = plotVMT(
            results,
            data,
            fileName=_withSuffix(args.output, "envelope"),
            title=f"envelope of {len(results)} load cases",
            **units,
        )
        plt.close(fig)
    if args.show or (args.output and not isPdf and not multi):
        (name, res), *_ = results.items()
        if multi:
            fig, _ = plotVMT(
                results,
                data,
                show=args.show,
                title=f"envelope of {len(results)} load cases",
                **units,
            )
        else:
            fig, _ = plotVMT(
                res,
                data,
                fileName=None if isPdf else args.output,
                show=args.show,
                title=name,
                **units,
            )
        plt.close(fig)


def _printTables(results, envelope, stream):
    """Print the station tables of every case and of the envelope."""
    for name, res in results.items():
        if envelope is not None:
            stream.write(f"case: {name}\n")
        stream.write(f"{'s':>14s} {'V':>16s} {'M':>16s} {'T':>16s}\n")
        for s, V, M, T in zip(res.s, res.V, res.M, res.T, strict=True):
            stream.write(f"{s:14.6e} {V:16.8e} {M:16.8e} {T:16.8e}\n")
    if envelope is not None:
        cols = ("Vmin", "Vmax", "Mmin", "Mmax", "Tmin", "Tmax")
        stream.write("envelope\n")
        stream.write(f"{'s':>14s}" + "".join(f" {c:>16s}" for c in cols) + "\n")
        for i, s in enumerate(envelope.s):
            row = "".join(f" {getattr(envelope, c)[i]:16.8e}" for c in cols)
            stream.write(f"{s:14.6e}{row}\n")


def main(argv=None):
    """
    Command-line entry point.

    Parameters
    ----------
    argv : list of str, optional
        Arguments without the program name; defaults to ``sys.argv[1:]``.

    Returns
    -------
    int
        ``0`` on success, ``2`` on a user or data error.
    """
    parser = buildParser()
    args = parser.parse_args(argv)
    try:
        # Only the first file is kept in memory; the other cases are loaded
        # one at a time by computeVMTCases
        data = loadF5(args.f5Files[0])
        if args.list_components:
            for name, count in listComponents(data):
                sys.stdout.write(f"{name}\t{count} elements\n")
            return 0
        components = _parseComponents(args.components)
        meta = {"verticalDir": list(args.vertical_dir), "components": components}
        axisPts, stations = _resolveAxis(data, components, args, meta)

        results = computeVMTCases(
            [data, *args.f5Files[1:]],
            axisPts,
            names=_caseNames(args.f5Files),
            verticalDir=args.vertical_dir,
            numStations=args.num_stations,
            components=components,
            includeReactions=False if args.no_reactions else None,
            stations=stations,
            stationMode=args.station_mode,
        )
        results = {
            name: scaleVMTResult(res, args.force_scale, args.length_scale)
            for name, res in results.items()
        }
        envelope = computeEnvelope(results) if len(results) > 1 else None

        if args.csv:
            _writeCsvFiles(results, envelope, args.csv, meta)
        if args.output or args.show:
            _writeFigures(results, data, args)
        if not (args.csv or args.output or args.show):
            _printTables(results, envelope, sys.stdout)
        return 0
    except (OSError, ValueError, ImportError) as exc:
        sys.stderr.write(f"error: {exc}\n")
        return 2


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
