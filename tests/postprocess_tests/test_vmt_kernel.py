"""
Unit tests for tacs.postprocess that need no TACS solve.

They exercise the VMT kernel, the axis deduction, the component selection,
the envelope, the CSV writers and the plots on synthetic nodal data with
hand-derived expectations. The sign convention under test is that of
:mod:`tacs.postprocess.vmt`: axis tangent t, vertical axis v, bending axis
b = v x t, V = F . v, M = Mom . b, T = Mom . t, so that dM/ds = V.
"""

import csv
import os
import re
import struct
import tempfile
import unittest
import warnings
from dataclasses import replace

import numpy as np

from tacs import TACS
from tacs.postprocess import (
    F5Data,
    VMTResult,
    computeEnvelope,
    computeVMT,
    computeVMTCases,
    computeVMTFromF5,
    deduceVMTAxis,
    loadF5,
    plotVMT,
    plotVMTReport,
    scaleVMTResult,
    selectComponents,
    writeVMTCsv,
    writeVMTEnvelopeCsv,
)
from tacs.postprocess.plotting import _buildSilhouette

try:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except ImportError:  # pragma: no cover
    matplotlib = None

P = 1000.0
STRAIGHT_AXIS = [[0.0, 0.0, 0.0], [10.0, 0.0, 0.0]]
TIP = [[10.0, 0.0, 0.0]]
UP = [[0.0, 0.0, P]]


def makeF5Data(X, ltypes, ptr, conn, comps=None, componentNames=("comp",), loads=None):
    """
    Build an F5Data object from raw arrays.

    ``loads`` is an optional dict of nodal columns (``fx`` ... ``rmz``) that
    are appended to the coordinates.
    """
    X = np.asarray(X, dtype=np.float64)
    comps = np.zeros(len(ltypes), dtype=np.intp) if comps is None else np.asarray(comps)
    varNames = ["X", "Y", "Z"]
    columns = [X]
    for name, values in (loads or {}).items():
        varNames.append(name)
        columns.append(np.asarray(values, dtype=np.float64).reshape(-1, 1))
    return F5Data(
        fileName="synthetic",
        varNames=tuple(varNames),
        data=np.hstack(columns),
        comps=comps,
        ltypes=np.asarray(ltypes, dtype=np.intp),
        ptr=np.asarray(ptr, dtype=np.intp),
        conn=np.asarray(conn, dtype=np.intp),
        componentNames=tuple(componentNames),
    )


def lineModel(X, loads=None, reactions=None):
    """A chain of line elements through the nodes of ``X`` with optional loads."""
    n = len(X)
    columns = {}
    if loads is not None:
        for k, name in enumerate(("fx", "fy", "fz")):
            columns[name] = np.asarray(loads)[:, k]
        for name in ("mx", "my", "mz"):
            columns[name] = np.zeros(n)
    if reactions is not None:
        for k, name in enumerate(("rfx", "rfy", "rfz")):
            columns[name] = np.asarray(reactions)[:, k]
        for name in ("rmx", "rmy", "rmz"):
            columns[name] = np.zeros(n)
    conn = np.repeat(np.arange(n), 2)[1:-1]
    return makeF5Data(
        X, [TACS.LINE_ELEMENT] * (n - 1), 2 * np.arange(n), conn, loads=columns
    )


def arcLength(axisPts):
    return np.concatenate(
        [[0.0], np.cumsum(np.linalg.norm(np.diff(axisPts, axis=0), axis=1))]
    )


class TestComputeVMT(unittest.TestCase):
    """The kernel on a straight axis: free-body sums, frames and options."""

    def setUp(self):
        warnings.simplefilter("ignore", UserWarning)

    def test_tip_force_straight_axis(self):
        """An upward tip load gives V = -P and M = P (L - s) on the cantilever."""
        result = computeVMT(TIP, UP, STRAIGHT_AXIS, numStations=11)
        s = np.linspace(0.0, 10.0, 11)
        np.testing.assert_allclose(result.s, s)
        np.testing.assert_array_equal(result.segment, 0)
        np.testing.assert_allclose(result.V, np.where(s < 10.0, -P, 0.0))
        np.testing.assert_allclose(result.M, P * (10.0 - s))
        np.testing.assert_allclose(result.T, 0.0)
        np.testing.assert_allclose(result.force[:-1], [[0.0, 0.0, P]] * 10)
        np.testing.assert_allclose(result.moment[:-1, 1], -P * (10.0 - s[:-1]))
        self.assertEqual(result.axisLength, 10.0)
        np.testing.assert_allclose(result.verticalDir, [0.0, 0.0, -1.0])
        self.assertIsNone(result.includeReactions)
        self.assertIsNone(result.elemMask)
        self.assertEqual(result.lengthScale, 1.0)

    def test_moment_derivative_equals_shear(self):
        """dM/ds = V between stations that cross no node, for random loads."""
        rng = np.random.default_rng(0)
        X = np.column_stack(
            [np.arange(1, 10, dtype=float), rng.normal(size=9), rng.normal(size=9)]
        )
        F = rng.normal(size=(9, 3))
        M = rng.normal(size=(9, 3))
        stations = np.linspace(4.1, 4.9, 5)
        result = computeVMT(X, F, STRAIGHT_AXIS, M=M, stations=stations)
        dMds = np.diff(result.M) / np.diff(result.s)
        np.testing.assert_allclose(dMds, result.V[:-1], rtol=1e-10, atol=1e-10)
        # The in-plane pair obeys the same relation with the opposite sign
        dMds = np.diff(result.inPlaneMoment) / np.diff(result.s)
        np.testing.assert_allclose(dMds, -result.inPlaneShear[:-1], rtol=1e-10)

    def test_offset_force_produces_torque(self):
        """A load off the axis adds a torque equal to its offset times the load."""
        c = 2.0
        result = computeVMT([[10.0, c, 0.0]], UP, STRAIGHT_AXIS, numStations=3)
        np.testing.assert_allclose(result.V, [-P, -P, 0.0])
        np.testing.assert_allclose(result.M, [10.0 * P, 5.0 * P, 0.0])
        np.testing.assert_allclose(result.T, [c * P, c * P, 0.0])

    def test_pure_moment(self):
        """A nodal moment is carried unchanged along the axis."""
        result = computeVMT(
            TIP, [[0.0, 0.0, 0.0]], STRAIGHT_AXIS, M=[[5.0, 7.0, 11.0]], numStations=2
        )
        np.testing.assert_allclose(result.V, 0.0)
        np.testing.assert_allclose(result.T, [5.0, 0.0])
        np.testing.assert_allclose(result.M, [-7.0, 0.0])
        np.testing.assert_allclose(result.inPlaneMoment, [-11.0, 0.0])
        np.testing.assert_allclose(result.bendingAxis[0], [0.0, -1.0, 0.0])

    def test_all_six_components(self):
        """Every local component of a tip load on a straight axis."""
        cases = {
            # load: (axialForce, inPlaneShear, V, T, M at s, inPlaneMoment at s)
            (P, 0.0, 0.0): (P, 0.0, 0.0, 0.0, 0.0, 0.0),
            (0.0, P, 0.0): (0.0, -P, 0.0, 0.0, 0.0, -P * (10.0 - 4.0)),
            (0.0, 0.0, P): (0.0, 0.0, -P, 0.0, P * (10.0 - 4.0), 0.0),
        }
        for load, expected in cases.items():
            with self.subTest(load=load):
                result = computeVMT(TIP, [load], STRAIGHT_AXIS, stations=[4.0])
                got = (
                    result.axialForce[0],
                    result.inPlaneShear[0],
                    result.V[0],
                    result.T[0],
                    result.M[0],
                    result.inPlaneMoment[0],
                )
                np.testing.assert_allclose(got, expected, atol=1e-12)
                np.testing.assert_allclose(
                    result.localForce[0],
                    np.array(load)
                    @ np.array(
                        [
                            result.tangent[0],
                            result.bendingAxis[0],
                            result.verticalAxis[0],
                        ]
                    ).T,
                )

    def test_local_frame_on_swept_dihedral_axis(self):
        """The local frame is orthonormal and right-handed on a skewed axis."""
        axis = [[0.0, 0.0, 0.0], [10.0, 5.0, 2.0]]
        load = np.array([[3.0, -7.0, 11.0]])
        result = computeVMT([[8.0, 3.0, 4.0]], load, axis, numStations=3)
        for row in range(3):
            frame = np.array(
                [result.tangent[row], result.bendingAxis[row], result.verticalAxis[row]]
            )
            np.testing.assert_allclose(frame @ frame.T, np.eye(3), atol=1e-14)
            np.testing.assert_allclose(np.linalg.det(frame), 1.0, atol=1e-14)
            np.testing.assert_allclose(
                result.bendingAxis[row],
                np.cross(result.verticalAxis[row], result.tangent[row]),
                atol=1e-14,
            )
        # The vertical axis keeps the sense of the vertical direction
        self.assertLess(result.verticalAxis[0] @ [0.0, 0.0, -1.0], 0.0 + 1.0)
        self.assertGreater(result.verticalAxis[0] @ [0.0, 0.0, -1.0], 0.0)
        # The global resultant is the full load while the node is outboard
        np.testing.assert_allclose(result.force[0], load[0])
        np.testing.assert_allclose(
            result.localForce[0],
            [
                load[0] @ result.tangent[0],
                load[0] @ result.bendingAxis[0],
                load[0] @ result.verticalAxis[0],
            ],
        )
        np.testing.assert_allclose(
            np.linalg.norm(result.localForce[0]), np.linalg.norm(load[0])
        )

    def test_vertical_dir_scaling_and_orthogonalisation(self):
        """The vertical direction may be unnormalised and skewed from the axis."""
        ref = computeVMT(TIP, UP, STRAIGHT_AXIS, numStations=4)
        scaled = computeVMT(
            TIP, UP, STRAIGHT_AXIS, verticalDir=(0.0, 0.0, -5.0), numStations=4
        )
        np.testing.assert_allclose(scaled.V, ref.V)
        np.testing.assert_allclose(scaled.M, ref.M)
        np.testing.assert_allclose(scaled.verticalDir, [0.0, 0.0, -1.0])
        skew = computeVMT(
            TIP, UP, STRAIGHT_AXIS, verticalDir=(0.3, 0.0, -1.0), numStations=4
        )
        np.testing.assert_allclose(np.linalg.norm(skew.verticalAxis, axis=1), 1.0)
        np.testing.assert_allclose(
            np.einsum("ij,ij->i", skew.verticalAxis, skew.tangent), 0.0, atol=1e-14
        )
        np.testing.assert_allclose(skew.V, ref.V)

    def test_vertical_dir_parallel_to_axis_raises(self):
        with self.assertRaises(ValueError) as ctx:
            computeVMT(TIP, UP, STRAIGHT_AXIS, verticalDir=(1.0, 0.0, 0.0))
        self.assertIn("segment 0", str(ctx.exception))

    def test_projection_clamps_and_kink_tie(self):
        """Node arc lengths are those of the closest axis point, clamped at the ends."""
        axis = [[0.0, 0.0, 0.0], [10.0, 0.0, 0.0], [10.0, 10.0, 0.0]]
        X = [[-3.0, 1.0, 0.0], [10.0, 12.0, 0.5], [12.0, -2.0, 0.0], [5.0, 3.0, 0.0]]
        result = computeVMT(X, np.zeros((4, 3)), axis, numStations=2)
        self.assertEqual(result.nodeS[0], 0.0)
        self.assertEqual(result.nodeS[1], 20.0)
        self.assertEqual(result.nodeS[2], 10.0)
        self.assertAlmostEqual(result.nodeS[3], 5.0)

    def test_station_tolerance(self):
        """Nodes within stationTol of the cut plane count as inboard."""
        L = 10.0
        tol = 1e-6 * L
        X = [[5.0, 0.0, 0.0], [5.0 + 2.0 * tol, 0.0, 0.0], [5.0 + 0.5 * tol, 0.0, 0.0]]
        F = [[0.0, 0.0, 1.0], [0.0, 0.0, 10.0], [0.0, 0.0, 100.0]]
        result = computeVMT(X, F, STRAIGHT_AXIS, stations=[5.0])
        np.testing.assert_allclose(result.V, [-10.0])
        # float32 round trip of a node ring at the root is still excluded
        X32 = np.array([[0.0, 0.3, 0.7], [10.0, 0.0, 0.0]], dtype=np.float32).astype(
            np.float64
        )
        result = computeVMT(
            X32, [[0.0, 0.0, -P], [0.0, 0.0, P]], STRAIGHT_AXIS, numStations=3
        )
        np.testing.assert_allclose(result.V, [-P, -P, 0.0])

    def test_root_reaction_rule(self):
        """Reactions on the root cut are excluded; inboard of it they cancel."""
        X = [[10.0, 0.0, 0.0], [0.0, 0.0, 0.0]]
        F = [[0.0, 0.0, P], [0.0, 0.0, -P]]
        M = [[0.0, 0.0, 0.0], [0.0, 10.0 * P, 0.0]]
        result = computeVMT(X, F, STRAIGHT_AXIS, M=M, numStations=3)
        np.testing.assert_allclose(result.V, [-P, -P, 0.0])
        np.testing.assert_allclose(result.M, [10.0 * P, 5.0 * P, 0.0])
        extended = computeVMT(
            X, F, [[-2.0, 0.0, 0.0], [10.0, 0.0, 0.0]], M=M, numStations=3
        )
        np.testing.assert_allclose(extended.V, [0.0, -P, 0.0])
        np.testing.assert_allclose(extended.M[0], 0.0, atol=1e-12)

    def test_midpoint_stations(self):
        result = computeVMT(
            TIP, UP, STRAIGHT_AXIS, numStations=4, stationMode="midpoint"
        )
        np.testing.assert_allclose(result.s, [1.25, 3.75, 6.25, 8.75])
        np.testing.assert_allclose(result.V, -P)

    def test_node_mask(self):
        X = [[10.0, 0.0, 0.0], [5.0, 0.0, 0.0]]
        F = [[0.0, 0.0, P], [0.0, 0.0, 7.0 * P]]
        result = computeVMT(X, F, STRAIGHT_AXIS, numStations=2, nodeMask=[True, False])
        np.testing.assert_allclose(result.V, [-P, 0.0])
        self.assertEqual(result.nodeS.shape, (1,))

    def test_scale_result(self):
        """Scaling converts units consistently and records the length factor."""
        result = computeVMT([[10.0, 2.0, 0.0]], UP, STRAIGHT_AXIS, numStations=11)
        self.assertIs(scaleVMTResult(result), result)
        scaled = scaleVMTResult(result, forceScale=2.0, lengthScale=3.0)
        np.testing.assert_allclose(scaled.s, 3.0 * result.s)
        np.testing.assert_allclose(scaled.nodeS, 3.0 * result.nodeS)
        np.testing.assert_allclose(scaled.V, 2.0 * result.V)
        np.testing.assert_allclose(scaled.M, 6.0 * result.M)
        np.testing.assert_allclose(scaled.T, 6.0 * result.T)
        np.testing.assert_allclose(scaled.localForce, 2.0 * result.localForce)
        np.testing.assert_allclose(scaled.localMoment, 6.0 * result.localMoment)
        np.testing.assert_allclose(scaled.force, 2.0 * result.force)
        np.testing.assert_allclose(scaled.moment, 6.0 * result.moment)
        np.testing.assert_allclose(scaled.stationPoints, 3.0 * result.stationPoints)
        np.testing.assert_allclose(scaled.axisPoints, 3.0 * result.axisPoints)
        self.assertAlmostEqual(scaled.axisLength, 30.0)
        self.assertEqual(scaled.lengthScale, 3.0)
        self.assertEqual(scaleVMTResult(scaled, lengthScale=2.0).lengthScale, 6.0)
        np.testing.assert_array_equal(scaled.segment, result.segment)
        # The unit frame is not a length and must be untouched
        np.testing.assert_allclose(scaled.tangent, result.tangent)
        np.testing.assert_allclose(scaled.verticalAxis, result.verticalAxis)
        np.testing.assert_allclose(scaled.verticalDir, result.verticalDir)
        # dM/ds = V still holds after scaling
        np.testing.assert_allclose(
            np.diff(scaled.M) / np.diff(scaled.s), scaled.V[:-1], atol=1e-9
        )
        for bad in (0.0, -1.0, np.inf, np.nan, "abc"):
            with self.subTest(bad=bad):
                with self.assertRaises(ValueError):
                    scaleVMTResult(result, forceScale=bad)
                with self.assertRaises(ValueError):
                    scaleVMTResult(result, lengthScale=bad)

    def test_invalid_input(self):
        X, F = [[1.0, 0.0, 0.0]], [[0.0, 0.0, 1.0]]
        bad = {
            "single axis point": dict(axisPts=[[0.0, 0.0, 0.0]]),
            "zero-length axis": dict(axisPts=[[1.0, 1.0, 1.0], [1.0, 1.0, 1.0]]),
            "no stations": dict(axisPts=STRAIGHT_AXIS, numStations=0),
            "station beyond tip": dict(axisPts=STRAIGHT_AXIS, stations=[11.0]),
            "zero vertical": dict(axisPts=STRAIGHT_AXIS, verticalDir=(0.0, 0.0, 0.0)),
            "bad mode": dict(axisPts=STRAIGHT_AXIS, stationMode="nope"),
            "wrong F shape": dict(axisPts=STRAIGHT_AXIS, F=[[0.0, 0.0]]),
            "wrong mask": dict(axisPts=STRAIGHT_AXIS, nodeMask=[True, False]),
        }
        for name, kwargs in bad.items():
            with self.subTest(name):
                kwargs = {"F": F, **kwargs}
                with self.assertRaises(ValueError):
                    computeVMT(X, **kwargs)
        with self.assertRaises(ValueError):
            computeVMT(X, [[0.0, 0.0, np.nan]], STRAIGHT_AXIS)
        # The axis is required: there is no implicit deduction in the kernel
        with self.assertRaises(TypeError):
            computeVMT(X, F)


class TestKinkedAxis(unittest.TestCase):
    """Rows on both sides of an axis vertex and the row rule."""

    def setUp(self):
        warnings.simplefilter("ignore", UserWarning)
        self.axis = [[0.0, 0.0, 0.0], [10.0, 0.0, 0.0], [20.0, 10.0, 0.0]]
        self.L1 = 10.0 * np.sqrt(2.0)
        self.tip = [[20.0, 10.0, 0.0]]

    def test_two_rows_at_the_kink(self):
        """The kink gets one row per segment, with that segment's frame and cut."""
        stations = [0.0, 5.0, 10.0, 10.0 + 0.5 * self.L1, 10.0 + self.L1]
        result = computeVMT(self.tip, UP, self.axis, stations=stations)
        np.testing.assert_allclose(
            result.s, [0.0, 5.0, 10.0, 10.0, 10.0 + 0.5 * self.L1, 10.0 + self.L1]
        )
        np.testing.assert_array_equal(result.segment, [0, 0, 0, 1, 1, 1])
        np.testing.assert_allclose(result.V, [-P] * 5 + [0.0])
        # Inboard segment (t = +x): the tip is 10 off the axis, so torque 10 P
        # and bending P times the x distance
        np.testing.assert_allclose(result.tangent[:3], [[1.0, 0.0, 0.0]] * 3)
        np.testing.assert_allclose(result.M[:3], [20.0 * P, 15.0 * P, 10.0 * P])
        np.testing.assert_allclose(result.T[:3], 10.0 * P)
        # Outboard segment: the tip is on the axis, no torque, M = P * distance
        np.testing.assert_allclose(result.tangent[3], [1.0, 1.0, 0.0] / np.sqrt(2.0))
        np.testing.assert_allclose(result.M[3:], [self.L1 * P, 0.5 * self.L1 * P, 0.0])
        np.testing.assert_allclose(result.T[3:], 0.0, atol=1e-9)
        np.testing.assert_allclose(
            result.bendingAxis[3], [1.0, -1.0, 0.0] / np.sqrt(2.0)
        )
        # The global resultants of the two kink rows are identical
        np.testing.assert_allclose(result.force[2], result.force[3])
        np.testing.assert_allclose(result.moment[2], result.moment[3])

    def test_row_rule(self):
        """Kink rows are added whether or not a station lies there; ends are not."""
        cases = {
            # (numStations, mode): (expected s, expected segment)
            (3, "endpoint"): (
                [0.0, 10.0, 10.0, 0.5 * (10.0 + self.L1), 10.0 + self.L1],
                [0, 0, 1, 1, 1],
            ),
            (2, "midpoint"): (
                [0.25 * (10.0 + self.L1), 10.0, 10.0, 0.75 * (10.0 + self.L1)],
                [0, 0, 1, 1],
            ),
            (1, "endpoint"): ([0.0, 10.0, 10.0], [0, 0, 1]),
        }
        for (numStations, mode), (s, segment) in cases.items():
            with self.subTest(numStations=numStations, mode=mode):
                result = computeVMT(
                    self.tip, UP, self.axis, numStations=numStations, stationMode=mode
                )
                np.testing.assert_allclose(result.s, s)
                np.testing.assert_array_equal(result.segment, segment)
        # A straight axis has no extra rows
        result = computeVMT(TIP, UP, STRAIGHT_AXIS, numStations=7)
        self.assertEqual(result.s.shape, (7,))
        # A station within tolerance of the kink is merged into the kink rows
        result = computeVMT(self.tip, UP, self.axis, stations=[10.0 + 1e-9, 15.0])
        np.testing.assert_allclose(result.s, [10.0, 10.0, 15.0])
        # Zero-length segments are dropped before the rows are built
        doubled = [self.axis[0], self.axis[1], self.axis[1], self.axis[2]]
        result = computeVMT(self.tip, UP, doubled, numStations=3)
        self.assertEqual(result.axisPoints.shape, (3, 3))
        np.testing.assert_array_equal(result.segment, [0, 0, 1, 1, 1])

    def test_root_loads_independent_of_stations(self):
        """The root row is the same free body whatever the station count."""
        rng = np.random.default_rng(1)
        X = rng.uniform([0.0, -2.0, -1.0], [20.0, 12.0, 1.0], size=(40, 3))
        F = rng.normal(size=(40, 3))
        ref = computeVMT(X, F, self.axis, numStations=2)
        for numStations in (3, 7, 50):
            with self.subTest(numStations=numStations):
                result = computeVMT(X, F, self.axis, numStations=numStations)
                np.testing.assert_allclose(result.localForce[0], ref.localForce[0])
                np.testing.assert_allclose(result.localMoment[0], ref.localMoment[0])
                np.testing.assert_allclose(result.localForce[-1], ref.localForce[-1])


def taperedPlanform(rows=11):
    """
    Nodes of a swept, tapered box: span along y from 0 to 10, leading edge
    x = 0.2 y, trailing edge x = 2 + 0.1 y, two skins at z = -0.1 and 0.1.
    """
    X = []
    for y in np.linspace(0.0, 10.0, rows):
        for x in np.linspace(0.2 * y, 2.0 + 0.1 * y, 5):
            for z in (-0.1, 0.1):
                X.append([x, y, z])
    return np.array(X)


class TestDeduceVMTAxis(unittest.TestCase):
    """Axis deduction on a synthetic swept, tapered planform."""

    def setUp(self):
        warnings.simplefilter("ignore", UserWarning)
        self.X = taperedPlanform()
        self.y = np.linspace(0.0, 10.0, 11)

    def test_default_directions_and_fraction(self):
        """The span is deduced as +y and the axis follows the mid chord."""
        axisPts, stations, spanDir = deduceVMTAxis(self.X, numStations=11)
        y = self.y
        expected = np.column_stack([0.2 * y + 0.5 * (2.0 - 0.1 * y), y, 0.0 * y])
        np.testing.assert_allclose(axisPts, expected, atol=1e-12)
        np.testing.assert_allclose(stations, arcLength(axisPts))
        np.testing.assert_allclose(spanDir, [0.0, 1.0, 0.0])

    def test_chord_fraction_from_leading_edge(self):
        """The chord fraction is measured from the leading edge (smaller x)."""
        y = self.y
        leading = 0.2 * y
        chord = 2.0 - 0.1 * y
        cases = {
            # spanDir: the x coordinate of the quarter-chord axis, root to tip
            (0.0, 1.0, 0.0): leading + 0.25 * chord,
            (0.0, -1.0, 0.0): (leading + 0.25 * chord)[::-1],
        }
        for spanDir, expectedX in cases.items():
            with self.subTest(spanDir=spanDir):
                axisPts, _, _ = deduceVMTAxis(
                    self.X, spanDir=spanDir, chordFraction=0.25, numStations=11
                )
                np.testing.assert_allclose(axisPts[:, 0], expectedX)
        # The span direction need not be perpendicular to the vertical direction
        skew, _, _ = deduceVMTAxis(
            self.X, spanDir=(0.0, 1.0, 0.3), chordFraction=0.25, numStations=11
        )
        np.testing.assert_allclose(skew[:, 0], leading + 0.25 * chord, atol=0.05)
        # Vertical along +y turns the chord into the x-z plane: still from the
        # smaller x
        tall = self.X[:, [0, 2, 1]]
        axisPts, _, _ = deduceVMTAxis(
            tall, verticalDir=(0.0, 1.0, 0.0), chordFraction=0.0, numStations=11
        )
        np.testing.assert_allclose(axisPts[:, 0], leading, atol=1e-12)
        np.testing.assert_allclose(axisPts[:, 2], y)
        # With the span along x the chord has no x component and runs along
        # +y by convention; chordDir picks the other sense
        wide = self.X[:, [1, 0, 2]]
        axisPts, _, _ = deduceVMTAxis(wide, chordFraction=0.0, numStations=11)
        np.testing.assert_allclose(axisPts[:, 1], leading, atol=1e-12)
        axisPts, _, _ = deduceVMTAxis(
            wide, chordFraction=0.0, chordDir=(0.0, -1.0, 0.0), numStations=11
        )
        np.testing.assert_allclose(axisPts[:, 1], leading + chord, atol=1e-12)
        # chordDir only picks the sense: a skewed one gives the same axis
        skewed, _, _ = deduceVMTAxis(
            wide, chordFraction=0.0, chordDir=(0.5, -1.0, 0.3), numStations=11
        )
        np.testing.assert_allclose(skewed, axisPts)

    def test_span_direction_from_extent_and_root(self):
        """Without spanDir the longest extent is the span, oriented by rootMask."""
        wide = self.X[:, [1, 0, 2]]  # span along x
        axisPts, _, spanDir = deduceVMTAxis(wide, numStations=11)
        np.testing.assert_allclose(spanDir, [1.0, 0.0, 0.0])
        np.testing.assert_allclose(axisPts[:, 0], self.y)
        root = wide[:, 0] >= 10.0 - 1e-12
        axisPts, _, spanDir = deduceVMTAxis(wide, numStations=11, rootMask=root)
        np.testing.assert_allclose(spanDir, [-1.0, 0.0, 0.0])
        np.testing.assert_allclose(axisPts[:, 0], self.y[::-1])
        # The largest extent along the vertical direction is ignored
        tall = np.vstack([self.X, [[1.0, 5.0, -30.0]]])
        _, _, spanDir = deduceVMTAxis(tall, numStations=3)
        np.testing.assert_allclose(spanDir, [0.0, 1.0, 0.0])
        # An all-false root mask leaves the orientation alone
        _, _, spanDir = deduceVMTAxis(
            wide, numStations=3, rootMask=np.zeros(len(wide), dtype=bool)
        )
        np.testing.assert_allclose(spanDir, [1.0, 0.0, 0.0])

    def test_midpoint_mode_extends_to_root_and_tip(self):
        axisPts, stations, _ = deduceVMTAxis(
            self.X, numStations=5, stationMode="midpoint"
        )
        self.assertEqual(axisPts.shape, (7, 3))
        np.testing.assert_allclose(axisPts[:, 1], [0.0, 1.0, 3.0, 5.0, 7.0, 9.0, 10.0])
        self.assertEqual(stations.shape, (5,))
        self.assertGreater(stations[0], 0.0)
        self.assertLess(stations[-1], arcLength(axisPts)[-1])
        single, stations, _ = deduceVMTAxis(self.X, numStations=1)
        self.assertEqual(single.shape, (2, 3))
        np.testing.assert_allclose(stations, [0.0])

    def test_empty_bins_are_widened(self):
        rows = self.X[(self.X[:, 1] == 0.0) | (self.X[:, 1] == 10.0)]
        axisPts, _, _ = deduceVMTAxis(rows, numStations=5)
        self.assertTrue(np.all(np.isfinite(axisPts)))
        np.testing.assert_allclose(axisPts[:, 1], np.linspace(0.0, 10.0, 5))
        self.assertTrue(np.all(axisPts[:, 0] >= 1.0))
        self.assertTrue(np.all(axisPts[:, 0] <= 2.5))

    def test_node_mask(self):
        mask = self.X[:, 1] <= 5.0
        masked, _, _ = deduceVMTAxis(self.X, numStations=6, nodeMask=mask)
        direct, _, _ = deduceVMTAxis(self.X[mask], numStations=6)
        np.testing.assert_allclose(masked, direct)
        self.assertAlmostEqual(masked[-1, 1], 5.0)
        # rootMask is given over all nodes, like nodeMask
        root = self.X[:, 1] >= 5.0
        _, _, spanDir = deduceVMTAxis(
            self.X, numStations=6, nodeMask=mask, rootMask=root
        )
        np.testing.assert_allclose(spanDir, [0.0, -1.0, 0.0])

    def test_invalid_input(self):
        X = self.X
        bad = {
            "span parallel to vertical": dict(spanDir=(0.0, 0.0, 1.0)),
            "zero span": dict(spanDir=(0.0, 0.0, 0.0)),
            "text fraction": dict(chordFraction="abc"),
            "nan fraction": dict(chordFraction=np.nan),
            "no stations": dict(numStations=0),
            "bad mode": dict(stationMode="nope"),
            "empty mask": dict(nodeMask=np.zeros(X.shape[0], dtype=bool)),
            "wrong root mask": dict(rootMask=[True]),
            "zero chord dir": dict(chordDir=(0.0, 0.0, 0.0)),
            "chord dir normal to chord": dict(chordDir=(0.0, 1.0, 0.0)),
        }
        for name, kwargs in bad.items():
            with self.subTest(name):
                with self.assertRaises(ValueError):
                    deduceVMTAxis(X, **kwargs)
        # A single section has no extent along the given span, but a span is
        # still found along its chord when none is given
        with self.assertRaises(ValueError):
            deduceVMTAxis(X[X[:, 1] == 0.0], spanDir=(0.0, 1.0, 0.0))
        _, _, spanDir = deduceVMTAxis(X[X[:, 1] == 0.0], numStations=2)
        np.testing.assert_allclose(spanDir, [1.0, 0.0, 0.0])
        with self.assertRaises(ValueError):
            deduceVMTAxis(np.full((3, 3), np.nan))


class TestF5FrontEnd(unittest.TestCase):
    """computeVMTFromF5 and computeVMTCases on synthetic F5Data."""

    def setUp(self):
        warnings.simplefilter("ignore", UserWarning)
        # Cantilever along x with the support at the root node
        self.X = np.array([[0.0, 0.0, 0.0], [5.0, 0.0, 0.0], [10.0, 0.0, 0.0]])
        self.F = np.array([[0.0, 0.0, 0.0], [0.0, 0.0, P], [0.0, 0.0, P]])
        self.R = np.array([[0.0, 0.0, -2.0 * P], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]])
        self.data = lineModel(self.X, self.F, self.R)

    def test_loads_and_result_metadata(self):
        result = computeVMTFromF5(self.data, STRAIGHT_AXIS, numStations=3)
        np.testing.assert_allclose(result.V, [-2.0 * P, -P, 0.0])
        self.assertTrue(result.includeReactions)
        np.testing.assert_array_equal(result.elemMask, [True, True])
        np.testing.assert_allclose(result.verticalDir, [0.0, 0.0, -1.0])
        without = computeVMTFromF5(
            self.data, STRAIGHT_AXIS, numStations=3, includeReactions=False
        )
        self.assertFalse(without.includeReactions)
        np.testing.assert_allclose(without.V, result.V)
        noReactions = lineModel(self.X, self.F)
        with self.assertRaises(ValueError):
            computeVMTFromF5(noReactions, STRAIGHT_AXIS, includeReactions=True)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            result = computeVMTFromF5(noReactions, STRAIGHT_AXIS, numStations=3)
        self.assertFalse(result.includeReactions)
        self.assertTrue(any("rfx" in str(w.message) for w in caught))
        with self.assertRaises(ValueError):
            computeVMTFromF5(lineModel(self.X), STRAIGHT_AXIS)

    def test_deduced_axis_and_cases(self):
        """Without an axis the root is at the supports and the cases share it."""
        X = np.array(
            [
                [x, y, z]
                for y in (0.0, 5.0, 10.0)
                for x in (0.0, 2.0)
                for z in (-0.1, 0.1)
            ]
        )
        n = len(X)
        F = np.zeros((n, 3))
        F[X[:, 1] == 10.0, 2] = P
        R = np.zeros((n, 3))
        R[X[:, 1] == 0.0, 2] = -F[:, 2].sum() / 4.0
        data = lineModel(X, F, R)
        # Flip the model so the supports are at the far end of the span
        flipped = lineModel(X * [1.0, -1.0, 1.0] + [0.0, 10.0, 0.0], F, R)
        for name, model in (("plain", data), ("flipped", flipped)):
            with self.subTest(name):
                result = computeVMTFromF5(model, numStations=3)
                np.testing.assert_allclose(
                    result.axisPoints[[0, -1], 1],
                    [0.0, 10.0] if name == "plain" else [10.0, 0.0],
                )
                # Three vertices give two segments and a doubled middle row
                np.testing.assert_allclose(result.V, [-4.0 * P] * 3 + [0.0])
                np.testing.assert_array_equal(result.segment, [0, 0, 1, 1])
                np.testing.assert_allclose(
                    np.unique(result.s), arcLength(result.axisPoints)
                )
        results = computeVMTCases([data, data], names=["a", "a"], numStations=3)
        self.assertEqual(list(results), ["a", "a_2"])
        np.testing.assert_allclose(results["a"].axisPoints, results["a_2"].axisPoints)
        np.testing.assert_allclose(
            results["a"].V, computeVMTFromF5(data, numStations=3).V
        )
        with self.assertRaises(ValueError):
            computeVMTCases([data], names=["a", "b"])
        with self.assertRaises(ValueError):
            computeVMTCases([])
        # Unknown kernel options are reported as such
        with self.assertRaises(TypeError):
            computeVMTFromF5(data, STRAIGHT_AXIS, shearDir=(0.0, 0.0, -1.0))


class TestSelectionAndSilhouette(unittest.TestCase):
    """Component matching, node masks and the planform projection."""

    def test_quad4_polygon_order(self):
        """TACS tensor-product ordering (0,0), (1,0), (0,1), (1,1) is unwound."""
        X = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 1.0, 0.0]]
        data = makeF5Data(X, [TACS.QUAD_ELEMENT], [0, 4], [0, 1, 2, 3])
        result = computeVMT(
            X, np.zeros((4, 3)), [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]], numStations=2
        )
        sil = _buildSilhouette(result, data)
        self.assertEqual(sil.quads.shape, (1, 4, 2))
        xy = sil.quads[0]
        area = 0.5 * np.sum(
            xy[:, 0] * np.roll(xy[:, 1], -1) - np.roll(xy[:, 0], -1) * xy[:, 1]
        )
        self.assertAlmostEqual(abs(area), 1.0)
        # Without data only the axis and stations are projected
        bare = _buildSilhouette(result)
        self.assertEqual(bare.quads.shape, (0, 4, 2))
        np.testing.assert_allclose(bare.axisXY, [[0.0, 0.0], [1.0, 0.0]])

    def test_quad9_corners_and_other_layouts(self):
        """Higher-order corners, line elements, RBE multipliers and masks."""
        grid = (
            np.array([[i, j, 0.0] for j in range(3) for i in range(3)], dtype=float)
            / 2.0
        )
        X = np.vstack([grid, [[2.0, 0.0, 0.0], [3.0, 0.0, 0.0], [9.0, 9.0, 9.0]]])
        ltypes = [
            TACS.QUAD_QUADRATIC_ELEMENT,
            TACS.LINE_ELEMENT,
            TACS.RBE2_ELEMENT,
            TACS.POINT_ELEMENT,
        ]
        conn = list(range(9)) + [9, 10] + [9, 10, 11] + [8]
        ptr = [0, 9, 11, 14, 15]
        data = makeF5Data(
            X, ltypes, ptr, conn, comps=[0, 1, 1, 1], componentNames=("skin", "other")
        )
        result = computeVMT(
            X, np.zeros((12, 3)), [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]], numStations=2
        )
        sil = _buildSilhouette(result, data)
        self.assertEqual(sil.quads.shape, (1, 4, 2))
        np.testing.assert_allclose(
            sil.quads[0], [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]
        )
        self.assertEqual(sil.lines.shape, (1, 2, 2))
        self.assertEqual(sil.tris.shape[0], 0)
        # The element mask of the result restricts the drawing
        skinOnly = _buildSilhouette(
            replace(result, elemMask=np.array([True, False, False, False])), data
        )
        self.assertEqual(skinOnly.lines.shape[0], 0)
        # The silhouette is drawn in the scaled length unit
        scaled = _buildSilhouette(scaleVMTResult(result, lengthScale=10.0), data)
        np.testing.assert_allclose(scaled.quads, 10.0 * sil.quads)
        # Node selection: RBE2 [1 indep | 1 dep | 1 multiplier] drops node 11
        _, nodeMask = selectComponents(data)
        self.assertFalse(nodeMask[11])
        self.assertTrue(nodeMask[[9, 10, 8]].all())
        cases = {
            # selection: expected element mask
            "SK*": [True, False, False, False],
            "skin": [True, False, False, False],
            "KI": [True, False, False, False],
            "OTHER": [False, True, True, True],
            1: [False, True, True, True],
            ("skin", 1): [True, True, True, True],
        }
        for selection, expected in cases.items():
            with self.subTest(selection=selection):
                elemMask, _ = selectComponents(
                    data, list(selection) if isinstance(selection, tuple) else selection
                )
                np.testing.assert_array_equal(elemMask, expected)
        _, nodeMask = selectComponents(data, "SK*")
        self.assertEqual(nodeMask.sum(), 9)
        for bad in (["nope"], [7], [-1]):
            with self.subTest(bad=bad):
                with self.assertRaises(ValueError):
                    selectComponents(data, bad)


class TestCsv(unittest.TestCase):
    """CSV writers: columns, round trip and quoting."""

    def test_result_csv_round_trip(self):
        result = computeVMT([[10.0, 1.0, 0.0]], UP, STRAIGHT_AXIS, numStations=5)
        with tempfile.TemporaryDirectory() as tmp:
            fname = os.path.join(tmp, "vmt.csv")
            writeVMTCsv(result, fname, metadata={"case": "unit"})
            with open(fname) as fp:
                lines = fp.read().splitlines()
            meta = [line for line in lines if line.startswith("#")]
            header = lines[len(meta)].split(",")
            table = np.loadtxt(
                fname, delimiter=",", comments="#", skiprows=len(meta) + 1
            )
        self.assertIn("# case=unit", meta)
        self.assertIn("# lengthScale=1.0", meta)
        expected = [
            "s",
            "V",
            "M",
            "T",
            "axialForce",
            "inPlaneShear",
            "inPlaneMoment",
            "Fx",
            "Fy",
            "Fz",
            "Mx",
            "My",
            "Mz",
            "x",
            "y",
            "z",
            "tx",
            "ty",
            "tz",
            "bx",
            "by",
            "bz",
            "vx",
            "vy",
            "vz",
            "segment",
        ]
        self.assertEqual(header, expected)
        self.assertEqual(table.shape, (5, len(expected)))
        np.testing.assert_allclose(table[:, 0], result.s)
        np.testing.assert_allclose(table[:, 1], result.V)
        np.testing.assert_allclose(table[:, 2], result.M)
        np.testing.assert_allclose(table[:, 3], result.T)
        np.testing.assert_allclose(table[:, 7:10], result.force)
        np.testing.assert_allclose(table[:, 13:16], result.stationPoints)
        np.testing.assert_allclose(table[:, 16:19], result.tangent)
        np.testing.assert_allclose(table[:, 22:25], result.verticalAxis)
        np.testing.assert_array_equal(table[:, 25], result.segment)
        self.assertIsInstance(result, VMTResult)

    def test_envelope_csv_quotes_case_names(self):
        """Case names with commas survive the envelope CSV."""
        up = computeVMT(TIP, UP, STRAIGHT_AXIS, numStations=4)
        down = computeVMT(TIP, [[0.0, 0.0, -P]], STRAIGHT_AXIS, numStations=4)
        env = computeEnvelope({"pull-up, 2.5g": up, "push-over, -1g": down})
        with tempfile.TemporaryDirectory() as tmp:
            fname = os.path.join(tmp, "env.csv")
            writeVMTEnvelopeCsv(env, fname, metadata={"note": "unit"})
            with open(fname, newline="") as fp:
                rows = [row for row in csv.reader(fp) if not row[0].startswith("#")]
        self.assertEqual(
            rows[0][:7], ["s", "Vmin", "Vmax", "Mmin", "Mmax", "Tmin", "Tmax"]
        )
        self.assertEqual(len(rows), 5)
        self.assertEqual(rows[1][rows[0].index("VmaxCase")], "push-over, -1g")
        self.assertEqual(rows[1][rows[0].index("VminCase")], "pull-up, 2.5g")
        np.testing.assert_allclose(float(rows[1][2]), P)


class TestEnvelope(unittest.TestCase):
    """Envelopes and plots of several load cases."""

    @classmethod
    def setUpClass(cls):
        warnings.simplefilter("ignore", UserWarning)
        X = [[10.0, 0.0, 0.0], [10.0, 2.0, 0.0]]
        cls.up = computeVMT(
            X, [[0.0, 0.0, P], [0.0, 0.0, 0.0]], STRAIGHT_AXIS, numStations=6
        )
        cls.down = computeVMT(
            X, [[0.0, 0.0, -2.0 * P], [0.0, 0.0, 0.0]], STRAIGHT_AXIS, numStations=6
        )
        cls.twist = computeVMT(
            X, [[0.0, 0.0, 0.0], [0.0, 0.0, P]], STRAIGHT_AXIS, numStations=6
        )
        cls.cases = {"up": cls.up, "down": cls.down, "twist": cls.twist}

    def test_envelope_values_and_governing_case(self):
        # With verticalDir = -z the downward (-2P) case has the largest
        # positive shear and the most negative bending moment; "up" and
        # "twist" carry the same P load, but only "twist" applies it off the axis
        env = computeEnvelope(self.cases)
        self.assertEqual(env.caseNames, ("up", "down", "twist"))
        np.testing.assert_allclose(env.s, self.up.s)
        np.testing.assert_allclose(env.Vmax, self.down.V)
        np.testing.assert_allclose(env.Vmin, self.up.V)
        np.testing.assert_allclose(env.Mmin, self.down.M)
        np.testing.assert_allclose(env.Mmax, self.up.M)
        np.testing.assert_allclose(env.Tmax, self.twist.T)
        np.testing.assert_allclose(env.Tmin, 0.0)
        self.assertEqual(list(env.VmaxCase[:-1]), ["down"] * 5)
        self.assertEqual(list(env.MminCase[:-1]), ["down"] * 5)
        self.assertEqual(list(env.TmaxCase[:-1]), ["twist"] * 5)
        # Ties resolve to the first case in order
        self.assertEqual(list(env.VminCase[:-1]), ["up"] * 5)
        self.assertEqual(
            sorted(env.asDict()),
            sorted(
                ["s"]
                + [f"{k}{m}" for k in "VMT" for m in ("min", "max")]
                + [f"{k}{m}Case" for k in "VMT" for m in ("min", "max")]
            ),
        )

    def test_envelope_from_sequence_and_mismatch(self):
        env = computeEnvelope([self.up, self.down])
        self.assertEqual(env.caseNames, ("case 1", "case 2"))
        other = computeVMT(TIP, UP, STRAIGHT_AXIS, numStations=5)
        with self.assertRaises(ValueError):
            computeEnvelope({"a": self.up, "b": other})
        with self.assertRaises(ValueError):
            computeEnvelope({})

    def test_envelope_csv(self):
        env = computeEnvelope(self.cases)
        with tempfile.TemporaryDirectory() as tmp:
            fname = os.path.join(tmp, "env.csv")
            writeVMTEnvelopeCsv(env, fname, metadata={"note": "unit"})
            with open(fname) as fp:
                numMeta = sum(1 for line in fp if line.startswith("#"))
            table = np.genfromtxt(
                fname,
                delimiter=",",
                names=True,
                dtype=None,
                skip_header=numMeta,
                encoding=None,
            )
        np.testing.assert_allclose(table["Vmin"], env.Vmin)
        np.testing.assert_allclose(table["Tmax"], env.Tmax)
        self.assertEqual(list(table["VmaxCase"][:-1]), ["down"] * 5)

    @unittest.skipIf(matplotlib is None, "matplotlib not installed")
    def test_plot_units_and_scale(self):
        """Axis labels carry the units and the data is drawn as scaled."""
        scaled = {
            name: scaleVMTResult(res, forceScale=0.5, lengthScale=2.0)
            for name, res in self.cases.items()
        }
        fig, axes = plotVMT(scaled, forceUnit="lbf", lengthUnit="in")
        try:
            axPlan, axV, axM, axT = axes
            self.assertTrue(axV.get_ylabel().endswith("[lbf]"))
            self.assertTrue(axM.get_ylabel().endswith("[lbf·in]"))
            self.assertTrue(axT.get_ylabel().endswith("[lbf·in]"))
            self.assertTrue(axT.get_xlabel().endswith("[in]"))
            self.assertTrue(axPlan.get_xlabel().endswith("[in]"))
            self.assertTrue(axPlan.get_ylabel().endswith("[in]"))
            self.assertEqual(axV.get_xlim(), (0.0, 20.0))
            env = computeEnvelope(self.cases)
            # Case lines are drawn after the two envelope curves
            lineV = axV.get_lines()[-3]
            np.testing.assert_allclose(lineV.get_xdata(), 2.0 * self.up.s)
            np.testing.assert_allclose(lineV.get_ydata(), 0.5 * self.up.V)
            lineM = axM.get_lines()[-3]
            np.testing.assert_allclose(lineM.get_ydata(), self.up.M)
            from matplotlib.collections import PolyCollection

            band = [c for c in axV.collections if isinstance(c, PolyCollection)][0]
            verts = band.get_paths()[0].vertices
            self.assertAlmostEqual(verts[:, 1].min(), 0.5 * env.Vmin.min())
            self.assertAlmostEqual(verts[:, 1].max(), 0.5 * env.Vmax.max())
        finally:
            plt.close(fig)
        # Only a force unit: moments get no unit rather than a half label
        fig, axes = plotVMT(self.cases, forceUnit="N")
        try:
            self.assertTrue(axes[1].get_ylabel().endswith("[N]"))
            self.assertFalse(axes[2].get_ylabel().endswith("]"))
            self.assertFalse(axes[3].get_xlabel().endswith("]"))
        finally:
            plt.close(fig)

    @unittest.skipIf(matplotlib is None, "matplotlib not installed")
    def test_single_case_plot(self):
        """One result gives the station scatter rather than an envelope."""
        fig, axes = plotVMT(self.twist, title="twist")
        try:
            self.assertEqual(len(axes), 4)
            self.assertEqual(axes[0].get_title(), "twist")
            self.assertIsNone(axes[1].get_legend())
            np.testing.assert_allclose(
                axes[3].get_lines()[-1].get_ydata(), self.twist.T
            )
            scatter = [c for c in axes[3].collections if c.get_offsets().shape[0]]
            self.assertEqual(len(scatter), 1)
            self.assertEqual(scatter[0].get_offsets().shape, (6, 2))
        finally:
            plt.close(fig)
        with self.assertRaises(ValueError):
            plotVMT({})

    @unittest.skipIf(matplotlib is None, "matplotlib not installed")
    def test_envelope_plot_and_report(self):
        fig, axes = plotVMT(self.cases)
        try:
            self.assertEqual(len(axes), 4)
            # Envelope band plus one line per case in the shear panel legend
            labels = [t.get_text() for t in axes[1].get_legend().get_texts()]
            self.assertEqual(labels, ["envelope (min/max)", "up", "down", "twist"])
        finally:
            plt.close(fig)
        with tempfile.TemporaryDirectory() as tmp:
            fname = os.path.join(tmp, "report.pdf")
            pages = plotVMTReport(self.cases, fname, title="synthetic")
            self.assertEqual(pages, 4)
            with open(fname, "rb") as fp:
                content = fp.read()
            self.assertEqual(len(re.findall(rb"/Type\s*/Page\b", content)), 4)
            single = plotVMTReport({"up": self.up}, os.path.join(tmp, "one.pdf"))
            self.assertEqual(single, 1)


class TestLoadF5Errors(unittest.TestCase):
    """loadF5 reports missing, damaged and incomplete files as exceptions."""

    @staticmethod
    def _writeZone(fp, name, varNames, dtype, array):
        zname = name.encode() + b"\0"
        vname = varNames.encode() + b"\0"
        fp.write(
            struct.pack(
                "5i", dtype, array.shape[0], array.shape[1], len(zname), len(vname)
            )
        )
        fp.write(zname)
        fp.write(vname)
        fp.write(array.tobytes())

    def _writeMinimalF5(self, fname, truncate=False, dropZone=None):
        with open(fname, "wb") as fp:
            fp.write(struct.pack("i", 1))
            fp.write(struct.pack("i", 5) + b"comp\0")
            one = np.array([[0]], dtype=np.int32)
            ptr = np.array([[0], [1]], dtype=np.int32)
            for zone in ("components", "ltypes", "ptr", "connectivity"):
                if zone != dropZone:
                    self._writeZone(fp, zone, "", 0, ptr if zone == "ptr" else one)
            self._writeZone(
                fp,
                "continuous data t=0",
                "X,Y,Z",
                2,
                np.zeros((3, 3), dtype=np.float32),
            )
        if truncate:
            size = os.path.getsize(fname)
            with open(fname, "r+b") as fp:
                fp.truncate(size - 8)

    def test_errors(self):
        with tempfile.TemporaryDirectory() as tmp:
            good = os.path.join(tmp, "good.f5")
            self._writeMinimalF5(good)
            data = loadF5(good)
            self.assertEqual(data.componentNames, ("comp",))
            self.assertEqual(data.varNames, ("X", "Y", "Z"))
            self.assertEqual(data.numNodes, 3)
            self.assertEqual(data.numElements, 1)

            junk = os.path.join(tmp, "junk.f5")
            with open(junk, "wb") as fp:
                fp.write(b"\x07" * 100)
            truncated = os.path.join(tmp, "trunc.f5")
            self._writeMinimalF5(truncated, truncate=True)
            noconn = os.path.join(tmp, "noconn.f5")
            self._writeMinimalF5(noconn, dropZone="connectivity")
            for name, fname in (
                ("junk", junk),
                ("truncated", truncated),
                ("noconn", noconn),
            ):
                with self.subTest(name):
                    with self.assertRaises(ValueError) as ctx:
                        loadF5(fname)
                    self.assertIn(os.path.basename(fname), str(ctx.exception))
            with self.assertRaises(FileNotFoundError):
                loadF5(os.path.join(tmp, "missing.f5"))


if __name__ == "__main__":
    unittest.main()
