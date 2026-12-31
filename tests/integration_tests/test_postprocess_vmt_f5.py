"""
Round-trip tests for tacs.postprocess on f5 files written by pyTACS.

The beam model gives exact cantilever values, the clamped plate exercises
shell elements, pressure loads and reactions, and the coarse wingbox
exercises component filtering, RBE3/CONM2 handling, the deduced axis,
plotting and the command-line interface.
"""

import os
import re
import tempfile
import unittest
import warnings

import numpy as np
from mpi4py import MPI

from tacs import constitutive, elements, pytacs
from tacs.postprocess import (
    computeEnvelope,
    computeVMTCases,
    computeVMTFromF5,
    listComponents,
    loadF5,
    plotVMT,
    scaleVMTResult,
    selectComponents,
)
from tacs.postprocess.__main__ import main
from tacs.postprocess.f5 import _nodalLoads
from tacs.postprocess.plotting import _buildSilhouette

try:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except ImportError:  # pragma: no cover
    matplotlib = None

base_dir = os.path.dirname(os.path.abspath(__file__))
beam_bdf = os.path.join(base_dir, "./input_files/beam_model.bdf")
plate_bdf = os.path.join(base_dir, "./input_files/plate.bdf")
wingbox_bdf = os.path.join(base_dir, "./input_files/coarse_mdo_tutorial_wingbox.bdf")

QUIET = {"printLevel": 0}
BEAM_AXIS = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]
PLATE_AXIS = [[0.0, 0.5, 0.0], [1.0, 0.5, 0.0]]
# The wingbox span runs along z and the inertial loads act along y
WINGBOX_AXIS = [[4.0, 0.0, 0.0], [4.0, 0.0, 13.8]]
WINGBOX_VERTICAL = (0.0, -1.0, 0.0)


def solveAndWrite(problems, outputDir):
    """Solve every problem tightly and write its f5 file."""
    for problem in problems:
        problem.setOption("printLevel", 0)
        problem.setOption("L2Convergence", 1e-20)
        problem.setOption("L2ConvergenceRel", 1e-20)
        problem.solve()
        problem.writeSolution(outputDir=outputDir)


def f5Path(outputDir, name):
    return os.path.join(outputDir, f"{name}_000.f5")


def readCsv(fileName):
    """Read the numeric table of a result CSV, skipping the metadata and header."""
    with open(fileName) as fp:
        numMeta = sum(1 for line in fp if line.startswith("#"))
    return np.loadtxt(fileName, delimiter=",", comments="#", skiprows=numMeta + 1)


def makePlateProblems(comm):
    """Replicate the plate problems of test_shell_plate_quad.py."""
    fea_assembler = pytacs.pyTACS(plate_bdf, comm, options=QUIET)

    def elem_call_back(
        dv_num, comp_id, comp_descript, elem_descripts, global_dvs, **kwargs
    ):
        prop = constitutive.MaterialProperties(rho=2500.0, E=70e9, nu=0.3, ys=464.0e6)
        con = constitutive.IsoShellConstitutive(prop, t=0.005, tNum=dv_num)
        return elements.Quad4Shell(None, con), [100.0]

    fea_assembler.initialize(elem_call_back)
    point = fea_assembler.createStaticProblem(name="point_load")
    point.addLoadToNodes(
        81, np.array([0.0, 0.0, 1e4, 0.0, 0.0, 0.0]), nastranOrdering=True
    )
    pressure = fea_assembler.createStaticProblem(name="pressure")
    pressure.addPressureToComponents(
        fea_assembler.selectCompIDs(include="PLATE"), 100e3
    )
    return fea_assembler, [point, pressure]


class TestBeamModelVMT(unittest.TestCase):
    """Unit tip loads on a 1 m cantilever beam of Euler beam elements."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        fea_assembler = pytacs.pyTACS(beam_bdf, MPI.COMM_WORLD, options=QUIET)
        fea_assembler.initialize()
        problems = fea_assembler.createTACSProbsFromBDF()
        solveAndWrite(problems.values(), cls.tmp.name)
        cls.tol = dict(rtol=1e-6, atol=1e-7)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_tip_loads(self):
        """Each unit tip load shows up in exactly one local component."""
        cantilever = [1.0, 0.8, 0.6, 0.4, 0.2, 0.0]
        cases = {
            # case: (verticalDir, V, M, T, axialForce, inPlaneShear, inPlaneMoment)
            "z-shear": (None, [-1.0] * 5 + [0.0], cantilever, 0.0, 0.0, 0.0, 0.0),
            "x-torsion": (None, 0.0, 0.0, [1.0] * 5 + [0.0], 0.0, 0.0, 0.0),
            "y-shear": (
                None,
                0.0,
                0.0,
                0.0,
                0.0,
                [-1.0] * 5 + [0.0],
                [-v for v in cantilever],
            ),
            "y-shear-vertical": (
                (0.0, -1.0, 0.0),
                [-1.0] * 5 + [0.0],
                cantilever,
                0.0,
                0.0,
                0.0,
                0.0,
            ),
            "x-axial": (None, 0.0, 0.0, 0.0, [1.0] * 5 + [0.0], 0.0, 0.0),
        }
        for case, expected in cases.items():
            with self.subTest(case=case):
                verticalDir = expected[0]
                kwargs = {} if verticalDir is None else {"verticalDir": verticalDir}
                result = computeVMTFromF5(
                    f5Path(self.tmp.name, case.replace("-vertical", "")),
                    BEAM_AXIS,
                    numStations=6,
                    **kwargs,
                )
                got = (
                    result.V,
                    result.M,
                    result.T,
                    result.axialForce,
                    result.inPlaneShear,
                    result.inPlaneMoment,
                )
                for name, value, want in zip(
                    ("V", "M", "T", "axialForce", "inPlaneShear", "inPlaneMoment"),
                    got,
                    expected[1:],
                    strict=True,
                ):
                    np.testing.assert_allclose(value, want, err_msg=name, **self.tol)
                self.assertTrue(result.includeReactions)
                self.assertEqual(result.elemMask.sum(), result.elemMask.size)

    def test_reactions_and_equilibrium(self):
        """Reactions are excluded at the root cut and cancel inboard of it."""
        fname = f5Path(self.tmp.name, "z-shear")
        withR = computeVMTFromF5(fname, BEAM_AXIS, numStations=6, includeReactions=True)
        without = computeVMTFromF5(
            fname, BEAM_AXIS, numStations=6, includeReactions=False
        )
        np.testing.assert_allclose(withR.V, without.V, **self.tol)
        np.testing.assert_allclose(withR.M, without.M, **self.tol)
        self.assertFalse(without.includeReactions)
        extended = computeVMTFromF5(
            fname, [[-0.5, 0.0, 0.0], [1.0, 0.0, 0.0]], numStations=4
        )
        np.testing.assert_allclose(
            [extended.V[0], extended.M[0], extended.T[0]], 0.0, atol=1e-9
        )
        np.testing.assert_allclose(extended.V[1:], [-1.0, -1.0, 0.0], **self.tol)

    def test_line_elements_in_silhouette(self):
        data = loadF5(f5Path(self.tmp.name, "z-shear"))
        result = computeVMTFromF5(data, BEAM_AXIS, numStations=6)
        silhouette = _buildSilhouette(result, data)
        self.assertEqual(silhouette.lines.shape[0], data.numElements)
        self.assertEqual(silhouette.quads.shape[0], 0)
        if matplotlib is None:
            self.skipTest("matplotlib not installed")
        fig, axes = plotVMT(result, data)
        self.assertEqual(len(axes), 4)
        plt.close(fig)


class TestPlateVMT(unittest.TestCase):
    """A 1 m square plate clamped on all four edges, point and pressure loads."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        _, problems = makePlateProblems(MPI.COMM_WORLD)
        solveAndWrite(problems, cls.tmp.name)
        cls.tol = dict(rtol=1e-5, atol=1e-1)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_point_load(self):
        # The plate is clamped on all four edges, so reactions act outboard of
        # every station; sum the applied loads only to get a hand-checkable result
        result = computeVMTFromF5(
            f5Path(self.tmp.name, "point_load"),
            PLATE_AXIS,
            numStations=11,
            includeReactions=False,
        )
        # Node 81 sits at x = 0.5, exactly on the sixth station, so it counts
        # as inboard there
        np.testing.assert_allclose(result.V, [-1e4] * 5 + [0.0] * 6, **self.tol)
        np.testing.assert_allclose(
            result.M, [5000.0, 4000.0, 3000.0, 2000.0, 1000.0] + [0.0] * 6, **self.tol
        )
        np.testing.assert_allclose(result.T, 0.0, atol=1e-1)

    def test_pressure(self):
        result = computeVMTFromF5(
            f5Path(self.tmp.name, "pressure"),
            PLATE_AXIS,
            numStations=11,
            includeReactions=False,
        )
        # 100 kPa over 0.1 m x 0.1 m elements = 1000 N per element, 250 N per
        # corner. Every perimeter node is clamped, so its load row is zeroed
        # and only the 9 x 9 interior nodes carry 1000 N each: the root shear
        # is 81 kN, not the 100 kN total pressure load.
        np.testing.assert_allclose(result.V[0], -81000.0, **self.tol)
        np.testing.assert_allclose(result.V[5], -36000.0, **self.tol)
        np.testing.assert_allclose(result.M[5], 9000.0, **self.tol)
        np.testing.assert_allclose(result.V[-1], 0.0, atol=1e-1)
        np.testing.assert_allclose(result.T, 0.0, atol=1e-1)

    def test_reactions_close_equilibrium(self):
        """With the supports inboard of the root cut, the root loads vanish."""
        axis = [[-0.25, 0.5, 0.0], [1.25, 0.5, 0.0]]
        for name, rootShear in (("point_load", -1e4), ("pressure", -81000.0)):
            with self.subTest(case=name):
                fname = f5Path(self.tmp.name, name)
                withR = computeVMTFromF5(
                    fname, axis, numStations=4, includeReactions=True
                )
                np.testing.assert_allclose(
                    [withR.V[0], withR.M[0], withR.T[0]], 0.0, atol=1e-1
                )
                without = computeVMTFromF5(
                    fname, axis, numStations=4, includeReactions=False
                )
                np.testing.assert_allclose(without.V[0], rootShear, **self.tol)

    def test_component_filter(self):
        data = loadF5(f5Path(self.tmp.name, "point_load"))
        names = [name for name, _ in listComponents(data)]
        self.assertTrue(names)
        full = computeVMTFromF5(data, PLATE_AXIS, numStations=11)
        filtered = computeVMTFromF5(data, PLATE_AXIS, numStations=11, components=names)
        np.testing.assert_allclose(filtered.V, full.V)
        np.testing.assert_array_equal(filtered.elemMask, full.elemMask)
        with self.assertRaises(ValueError):
            computeVMTFromF5(data, PLATE_AXIS, components=["NOPE"])


class TestPlateVMTParallel(unittest.TestCase):
    """The f5 file of a two-process solve gives the same diagrams."""

    N_PROCS = 2

    def test_partition_invariance(self):
        comm = MPI.COMM_WORLD
        tmp = tempfile.TemporaryDirectory() if comm.rank == 0 else None
        tmpName = comm.bcast(tmp.name if tmp is not None else None, root=0)
        _, problems = makePlateProblems(comm)
        solveAndWrite(problems[:1], tmpName)
        comm.Barrier()
        error = None
        if comm.rank == 0:
            try:
                result = computeVMTFromF5(
                    f5Path(tmpName, "point_load"),
                    PLATE_AXIS,
                    numStations=11,
                    includeReactions=False,
                )
                np.testing.assert_allclose(
                    result.V, [-1e4] * 5 + [0.0] * 6, rtol=1e-5, atol=1e-1
                )
                np.testing.assert_allclose(
                    result.M,
                    [5000.0, 4000.0, 3000.0, 2000.0, 1000.0] + [0.0] * 6,
                    rtol=1e-5,
                    atol=1e-1,
                )
            except Exception as exc:  # noqa: BLE001 - re-raised on every rank below
                error = f"{type(exc).__name__}: {exc}"
            finally:
                tmp.cleanup()
        error = comm.bcast(error, root=0)
        self.assertIsNone(error, error)


class TestWingboxVMT(unittest.TestCase):
    """The coarse MDO tutorial wingbox under 2.5 g pull-up and -1 g push-over."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            fea_assembler = pytacs.pyTACS(wingbox_bdf, MPI.COMM_WORLD, options=QUIET)
            fea_assembler.initialize()
        pullup = fea_assembler.createStaticProblem("grav")
        pullup.addInertialLoad([0.0, -9.81 * 2.5, 0.0])
        pushover = fea_assembler.createStaticProblem("pushover")
        pushover.addInertialLoad([0.0, 9.81, 0.0])
        solveAndWrite([pullup, pushover], cls.tmp.name)
        cls.f5 = f5Path(cls.tmp.name, "grav")
        cls.f5Pushover = f5Path(cls.tmp.name, "pushover")
        cls.data = loadF5(cls.f5)
        cls.result = computeVMTFromF5(
            cls.data, WINGBOX_AXIS, verticalDir=WINGBOX_VERTICAL, numStations=20
        )

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_root_shear_matches_total_load(self):
        result = self.result
        for key in ("V", "M", "T", "localForce", "localMoment"):
            self.assertTrue(np.all(np.isfinite(getattr(result, key))), key)
        F, _, _ = _nodalLoads(self.data, includeReactions=False)
        np.testing.assert_allclose(result.V[0], -F[:, 1].sum(), rtol=1e-6)
        np.testing.assert_allclose(result.V[-1], 0.0)
        np.testing.assert_allclose(result.verticalDir, WINGBOX_VERTICAL)
        extended = computeVMTFromF5(
            self.data,
            [[4.0, 0.0, -1.0], [4.0, 0.0, 13.8]],
            verticalDir=WINGBOX_VERTICAL,
            numStations=5,
        )
        np.testing.assert_allclose(extended.V[0], 0.0, atol=1e-6 * abs(result.V[0]))

    def test_kinked_axis_rows(self):
        """A kink at the side of body gives two rows with different frames."""
        axis = [[2.625, 0.0, 0.0], [2.625, 0.0, 1.5], [8.175, 0.0, 13.8]]
        result = computeVMTFromF5(
            self.data, axis, verticalDir=WINGBOX_VERTICAL, numStations=20
        )
        self.assertEqual(result.s.shape, (22,))
        kink = np.flatnonzero(result.segment == 1)[0]
        self.assertEqual(result.segment[kink - 1], 0)
        np.testing.assert_allclose(result.s[kink - 1], result.s[kink])
        # The two rows cut the box with different planes and resolve the
        # resultants in different frames; each row is self-consistent
        self.assertGreater(
            np.arccos(result.tangent[kink - 1] @ result.tangent[kink]), 0.3
        )
        self.assertNotAlmostEqual(result.T[kink - 1], result.T[kink])
        for row in (kink - 1, kink):
            np.testing.assert_allclose(
                np.linalg.norm(result.localMoment[row]),
                np.linalg.norm(result.moment[row]),
            )
            np.testing.assert_allclose(
                np.linalg.norm(result.localForce[row]),
                np.linalg.norm(result.force[row]),
            )
        # Away from the kink the shear force is continuous
        np.testing.assert_allclose(result.V[kink - 1], result.V[kink], rtol=0.1)

    def test_deduced_axis(self):
        """The deduced axis runs root to tip at mid chord and mid depth."""
        result = computeVMTFromF5(
            self.data, verticalDir=WINGBOX_VERTICAL, numStations=20
        )
        # The root shear does not depend on the axis, the torque does
        np.testing.assert_allclose(result.V[0], self.result.V[0], rtol=1e-10)
        self.assertNotAlmostEqual(result.T[0], self.result.T[0])
        # One vertex per station and two rows at every interior vertex
        self.assertEqual(result.axisPoints.shape, (20, 3))
        arc = np.concatenate(
            [
                [0.0],
                np.cumsum(np.linalg.norm(np.diff(result.axisPoints, axis=0), axis=1)),
            ]
        )
        np.testing.assert_allclose(np.unique(result.s), arc)
        self.assertEqual(result.s.shape, (38,))
        # The span is deduced along z, pointing away from the clamped root.
        # Mid-chord of the unswept root section (spars at x = 1.25 and 4.0),
        # mid-chord of the tip (spars at x = 7.725 and 8.625), mid-depth y = 0
        np.testing.assert_allclose(result.axisPoints[0], [2.625, 0.0, 0.0], atol=1e-4)
        np.testing.assert_allclose(result.axisPoints[-1], [8.175, 0.0, 13.8], atol=1e-3)
        np.testing.assert_allclose(result.axisPoints[:, 1], 0.0, atol=1e-3)
        self.assertTrue(np.all(np.diff(result.axisPoints[:, 2]) > 0.0))
        # The chord fraction is measured from the leading (front, smaller x) spar
        front = computeVMTFromF5(
            self.data,
            verticalDir=WINGBOX_VERTICAL,
            chordFraction=0.0,
            numStations=20,
        )
        np.testing.assert_allclose(
            front.axisPoints[[0, -1], 0], [1.25, 7.725], atol=1e-3
        )
        explicitSpan = computeVMTFromF5(
            self.data,
            verticalDir=WINGBOX_VERTICAL,
            spanDir=(0.0, 0.0, 1.0),
            numStations=20,
        )
        np.testing.assert_allclose(explicitSpan.axisPoints, result.axisPoints)
        # The envelope of several cases works on the shared deduced axis
        results = computeVMTCases(
            [self.f5, self.f5Pushover], verticalDir=WINGBOX_VERTICAL, numStations=20
        )
        env = computeEnvelope(results)
        np.testing.assert_allclose(env.axisPoints, result.axisPoints)
        np.testing.assert_allclose(env.Vmax, result.V)

    def test_component_globs_and_rbe(self):
        names = listComponents(self.data)
        self.assertGreaterEqual(len(names), 90)
        # Every structural node of this coarse box lies on a skin, so restrict
        # to the upper skin only: the lower-skin nodes are then excluded and
        # the outboard load must strictly decrease
        cases = {
            # selection: (what it must match)
            "WING_U_SKIN*": "glob",
            "wing_u_skin": "substring",
            "U_SKIN": "substring",
        }
        for selection, rule in cases.items():
            with self.subTest(selection=selection, rule=rule):
                upper = computeVMTFromF5(
                    self.data,
                    WINGBOX_AXIS,
                    verticalDir=WINGBOX_VERTICAL,
                    numStations=20,
                    components=[selection],
                )
                self.assertLess(abs(upper.V[0]), 0.9 * abs(self.result.V[0]))
                self.assertGreater(abs(upper.V[0]), 0.1 * abs(self.result.V[0]))
                self.assertTrue(
                    all(
                        "U_SKIN" in self.data.componentNames[c]
                        for c in np.unique(self.data.comps[upper.elemMask])
                    )
                )
        # Whether the RBE3 / CONM2 pair of this model reaches the f5 file
        # depends on the pyTACS version; when it does, its trailing
        # Lagrange-multiplier node must be excluded from the load sum
        _, nodeMask = selectComponents(self.data)
        rbe = np.flatnonzero(self.data.ltypes == 25)
        if rbe.size:
            multiplier = self.data.conn[self.data.ptr[rbe[0] + 1] - 1]
            self.assertFalse(nodeMask[multiplier])
            self.assertEqual(nodeMask.sum(), self.data.numNodes - rbe.size)
        else:
            self.assertEqual(nodeMask.sum(), self.data.numNodes)

    @unittest.skipIf(matplotlib is None, "matplotlib not installed")
    def test_plot(self):
        png = os.path.join(self.tmp.name, "vmt.png")
        fig, axes = plotVMT(self.result, self.data, fileName=png)
        try:
            self.assertEqual(len(axes), 4)
            self.assertTrue(os.path.getsize(png) > 0)
            polys = [
                c
                for c in axes[0].collections
                if c.__class__.__name__ == "PolyCollection"
            ]
            self.assertEqual(sum(len(c.get_paths()) for c in polys), 91)
        finally:
            plt.close(fig)

    @unittest.skipIf(matplotlib is None, "matplotlib not installed")
    def test_plot_units_and_scale(self):
        """A scaled result is drawn, mesh included, in its own units."""
        scaled = scaleVMTResult(self.result, forceScale=1e-3, lengthScale=1e3)
        fig, axes = plotVMT(scaled, self.data, forceUnit="kN", lengthUnit="mm")
        try:
            axPlan, axV, axM, axT = axes
            self.assertTrue(axV.get_ylabel().endswith("[kN]"))
            self.assertTrue(axM.get_ylabel().endswith("[kN·mm]"))
            self.assertTrue(axT.get_xlabel().endswith("[mm]"))
            self.assertAlmostEqual(axV.get_xlim()[1], 1e3 * self.result.axisLength)
            np.testing.assert_allclose(
                axV.get_lines()[-1].get_ydata(), 1e-3 * self.result.V
            )
            np.testing.assert_allclose(axM.get_lines()[-1].get_ydata(), self.result.M)
            np.testing.assert_allclose(
                axM.get_lines()[-1].get_xdata(), 1e3 * self.result.s
            )
            # The planform silhouette is drawn in the scaled length unit
            polys = [
                c
                for c in axPlan.collections
                if c.__class__.__name__ == "PolyCollection"
            ]
            drawn = np.concatenate([p.vertices for c in polys for p in c.get_paths()])
            expected = _buildSilhouette(self.result, self.data).quads.reshape(-1, 2)
            self.assertAlmostEqual(
                np.ptp(drawn[:, 0]), 1e3 * np.ptp(expected[:, 0]), places=3
            )
        finally:
            plt.close(fig)

    def test_cases_and_envelope(self):
        results = computeVMTCases(
            [self.f5, self.f5Pushover],
            WINGBOX_AXIS,
            verticalDir=WINGBOX_VERTICAL,
            numStations=20,
        )
        self.assertEqual(list(results), ["grav_000", "pushover_000"])
        np.testing.assert_allclose(results["grav_000"].V, self.result.V)
        # A -1 g case is exactly -0.4 times the 2.5 g case (linear analysis)
        np.testing.assert_allclose(
            results["pushover_000"].V, -0.4 * self.result.V, rtol=1e-5, atol=1e-2
        )
        env = computeEnvelope(results)
        np.testing.assert_allclose(env.Vmax, self.result.V)
        np.testing.assert_allclose(env.Vmin, -0.4 * self.result.V, rtol=1e-5, atol=1e-2)
        self.assertEqual(list(env.VmaxCase[:-1]), ["grav_000"] * 19)

    def _cliArgs(self, *files, axis=True):
        argv = [*files, "--vertical-dir", "0", "-1", "0"]
        if axis:
            argv += ["--axis", "4", "0", "0", "4", "0", "13.8"]
        return argv

    def test_cli_multiple_cases(self):
        csv = os.path.join(self.tmp.name, "multi.csv")
        argv = self._cliArgs(self.f5, self.f5Pushover) + ["--csv", csv]
        if matplotlib is not None:
            pdf = os.path.join(self.tmp.name, "report.pdf")
            argv += ["--output", pdf]
        self.assertEqual(main(argv), 0)
        for suffix in ("grav_000", "pushover_000", "envelope"):
            self.assertTrue(
                os.path.getsize(os.path.join(self.tmp.name, f"multi_{suffix}.csv")) > 0
            )
        table = readCsv(os.path.join(self.tmp.name, "multi_grav_000.csv"))
        np.testing.assert_allclose(table[:, 1], self.result.V)
        if matplotlib is not None:
            with open(pdf, "rb") as fp:
                content = fp.read()
            self.assertEqual(len(re.findall(rb"/Type\s*/Page\b", content)), 3)
            png = os.path.join(self.tmp.name, "multi.png")
            self.assertEqual(main(argv[:-2] + ["--output", png]), 0)
            for suffix in ("grav_000", "pushover_000", "envelope"):
                self.assertTrue(
                    os.path.getsize(os.path.join(self.tmp.name, f"multi_{suffix}.png"))
                    > 0
                )

    def test_cli(self):
        csv = os.path.join(self.tmp.name, "vmt.csv")
        noOutput = self._cliArgs(self.f5)
        argv = noOutput + ["--csv", csv]
        if matplotlib is not None:
            png = os.path.join(self.tmp.name, "cli.png")
            argv += ["--output", png]
        self.assertEqual(main(argv), 0)
        table = readCsv(csv)
        np.testing.assert_allclose(table[:, 1], self.result.V)
        if matplotlib is not None:
            self.assertTrue(os.path.getsize(png) > 0)
            unitsPng = os.path.join(self.tmp.name, "units.png")
            unitsArgv = noOutput + [
                "--output",
                unitsPng,
                "--force-unit",
                "N",
                "--length-unit",
                "m",
                "--force-scale",
                "1e-3",
                "--length-scale",
                "1000",
            ]
            self.assertEqual(main(unitsArgv), 0)
            self.assertTrue(os.path.getsize(unitsPng) > 0)
        # Scale factors must be positive; argparse rejects them before any work
        for flag in ("--force-scale", "--length-scale"):
            for bad in ("0", "-2", "nan", "abc"):
                with self.subTest(flag=flag, bad=bad):
                    with self.assertRaises(SystemExit):
                        main(noOutput + [flag, bad])
        self.assertEqual(
            main(self._cliArgs(os.path.join(self.tmp.name, "missing.f5"))), 2
        )
        junk = os.path.join(self.tmp.name, "junk.f5")
        with open(junk, "wb") as fp:
            fp.write(b"\x07" * 100)
        self.assertEqual(main(self._cliArgs(junk)), 2)
        self.assertEqual(main([self.f5, "--axis", "0", "0", "0"]), 2)
        # Only the first file's components are listed
        self.assertEqual(main([self.f5, "--list-components"]), 0)

    def test_cli_deduced_axis(self):
        csv = os.path.join(self.tmp.name, "deduced.csv")
        argv = self._cliArgs(self.f5, axis=False) + [
            "--chord-fraction",
            "0.25",
            "--csv",
            csv,
        ]
        self.assertEqual(main(argv), 0)
        with open(csv) as fp:
            meta = [line for line in fp.read().splitlines() if line.startswith("#")]
        self.assertIn("# chordFraction=0.25", meta)
        self.assertIn("# spanDir=[0.0, 0.0, 1.0]", meta)
        table = readCsv(csv)
        result = computeVMTFromF5(
            self.data,
            verticalDir=WINGBOX_VERTICAL,
            chordFraction=0.25,
            numStations=20,
        )
        np.testing.assert_allclose(table[:, 1], result.V)
        np.testing.assert_allclose(table[:, 3], result.T)
        np.testing.assert_allclose(table[:, 13:16], result.stationPoints)
        np.testing.assert_array_equal(table[:, 25], result.segment)
        # The chord sense can be given explicitly; here it flips the fraction
        flipped = os.path.join(self.tmp.name, "flipped.csv")
        argv = self._cliArgs(self.f5, axis=False) + [
            "--chord-fraction",
            "0.75",
            "--chord-dir",
            "-1",
            "0",
            "0",
            "--csv",
            flipped,
        ]
        self.assertEqual(main(argv), 0)
        np.testing.assert_allclose(readCsv(flipped)[:, 13:16], result.stationPoints)
        # A span direction parallel to the vertical direction is a user error
        self.assertEqual(
            main(self._cliArgs(self.f5, axis=False) + ["--span-dir", "0", "1", "0"]),
            2,
        )
        for bad in ("nan", "abc"):
            with self.subTest(bad=bad):
                with self.assertRaises(SystemExit):
                    main([self.f5, "--chord-fraction", bad])


if __name__ == "__main__":
    unittest.main()
