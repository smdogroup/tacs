"""
Tests for when a StaticProblem reassembles its Jacobian (stiffness matrix) and refactors its preconditioner.

Assembling the Jacobian and factoring the preconditioner are the most expensive steps of a static solve, so a
StaticProblem should only redo them when something that affects the Jacobian has changed.
The tests observe this by counting calls to `assembler.assembleJacobian` and `PC.factor`, never by reading the
problem's private flags.
The full set of update rules is in the docstrings of the state machine rules below.
"""

import contextlib
import dataclasses
import functools
import itertools
import os
import unittest
from unittest import mock

import numpy as np
from mpi4py import MPI
from pyNastran.bdf.bdf import read_bdf

from tacs import constitutive, elements, pytacs

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
BDF_FILE = os.path.join(BASE_DIR, "./input_files/debug_plate.bdf")

# Load set ID of the GRAV card added to the mesh so addLoadFromBDF has something to read
BDF_GRAV_LOAD_ID = 1
# Magnitude of the pressure (and traction) loads applied to the plate
PRESSURE = 1.0e3
GRAVITY = np.array([0.0, 0.0, -9.81])
# Angular velocity used for centrifugal loads, about the origin
OMEGA = np.array([0.0, 0.0, 10.0])
SHELL_THICKNESS = 0.01

# Gives every problem created by makeProblem a unique name
problemCounter = itertools.count()


def makeElemCallBack(isNonlinear):
    """Return a pyTACS element callback creating linear or nonlinear isotropic aluminium shells."""
    shellClass = elements.Quad4NonlinearShell if isNonlinear else elements.Quad4Shell

    def elemCallBack(dvNum, compID, compDescript, elemDescripts, globalDVs, **kwargs):
        prop = constitutive.MaterialProperties(rho=2800.0, E=70e9, nu=0.3, ys=400e6)
        con = constitutive.IsoShellConstitutive(prop, t=SHELL_THICKNESS, tNum=dvNum)
        transform = elements.ShellRefAxisTransform(np.array([0.0, 1.0, 0.0]))
        return shellClass(transform, con)

    return elemCallBack


@functools.cache
def makeFeaAssembler(isNonlinear):
    """Create (once per element type) a pyTACS assembler for the debug plate with a GRAV load set added."""
    bdfInfo = read_bdf(BDF_FILE, xref=False, debug=False)
    bdfInfo.add_grav(BDF_GRAV_LOAD_ID, 9.81, [0.0, 0.0, -1.0])
    feaAssembler = pytacs.pyTACS(bdfInfo, comm=MPI.COMM_WORLD)
    feaAssembler.initialize(makeElemCallBack(isNonlinear))
    return feaAssembler


def makeProblem(isNonlinear):
    """Create a new static problem on the shared assembler, with a pressure load on the whole plate."""
    feaAssembler = makeFeaAssembler(isNonlinear)
    problem = feaAssembler.createStaticProblem(f"problem{next(problemCounter)}")
    problem.addPressureToComponents(feaAssembler.selectCompIDs(), PRESSURE)
    return problem


@dataclasses.dataclass
class ExpensiveCallCounts:
    """Number of Jacobian assemblies and preconditioner factorizations made inside a countExpensiveCalls block."""

    numAssemblies: int = 0
    numFactorizations: int = 0


@contextlib.contextmanager
def countExpensiveCalls(problem):
    """Count the problem's Jacobian assemblies and preconditioner factorizations made inside the block.

    The assembler and preconditioner are wrapped, not replaced, so every call still does its real work.
    The counts are filled in when the block exits.
    """
    counts = ExpensiveCallCounts()
    with (
        mock.patch.object(problem, "assembler", wraps=problem.assembler) as assembler,
        mock.patch.object(problem, "PC", wraps=problem.PC) as pc,
    ):
        yield counts
    counts.numAssemblies = assembler.assembleJacobian.call_count
    counts.numFactorizations = pc.factor.call_count


class Issue501RegressionTest(unittest.TestCase):
    """Regression test for smdogroup/tacs#501, run on two ranks to cover the parallel path."""

    N_PROCS = 2

    def test_repeated_linear_solve_reuses_factorization(self):
        """
        Given a linear static problem that has already been solved,
        when it is solved again with nothing changed,
        then the Jacobian is not reassembled and the preconditioner is not refactored.
        """
        problem = makeProblem(isNonlinear=False)
        problem.solve()
        with countExpensiveCalls(problem) as counts:
            problem.solve()
        self.assertEqual(counts.numAssemblies, 0)
        self.assertEqual(counts.numFactorizations, 0)


class GetResidualLoadScaleTest(unittest.TestCase):
    """Tests for evaluating the residual at a load scale other than the problem's own."""

    N_PROCS = 1

    def test_explicit_load_scale_matches_set_load_scale(self):
        """
        Given a solved linear problem at a load scale of 0.5,
        when getResidual is called with an explicit loadScale, writing into a TACS Vec and into a numpy array,
        then both results equal the residual computed after setLoadScale to that value,
        and the problem's own load scale is still 0.5.
        """
        problem = makeProblem(isNonlinear=False)
        problem.setLoadScale(0.5)
        problem.solve()

        resVec = problem.assembler.createVec()
        resArray = np.zeros(problem.getNumVariables(), dtype=problem.dtype)
        problem.getResidual(res=resVec, loadScale=2.0)
        problem.getResidual(res=resArray, loadScale=2.0)
        self.assertEqual(problem.getLoadScale(), 0.5)

        problem.setLoadScale(2.0)
        referenceArray = np.zeros_like(resArray)
        problem.getResidual(res=referenceArray)
        problem.setLoadScale(0.5)

        np.testing.assert_allclose(resVec.getArray(), referenceArray)
        np.testing.assert_allclose(resArray, referenceArray)


# Factor applied to a problem's node coordinates to give it a different Jacobian
NODE_SCALE = 1.1
# Factor applied to the design variables (shell thicknesses) to give a problem a different Jacobian
DV_SCALE = 1.01


def getJacobianArrays(problem):
    """Return the problem's Jacobian blocks as dense arrays."""
    return [block.toarray() for block in problem.getJacobian()]


class SharedAssemblerTest(unittest.TestCase):
    """Tests for problems that share one assembler, each with its own Jacobian and preconditioner."""

    N_PROCS = 1

    def test_update_jacobian_uses_this_problems_nodes(self):
        """
        Given two linear problems on one assembler, the first with its nodes scaled by NODE_SCALE,
        when the second is solved and then the first calls updateJacobian,
        then the first problem's Jacobian differs from the second's.
        """
        scaledProblem = makeProblem(isNonlinear=False)
        otherProblem = makeProblem(isNonlinear=False)
        scaledProblem.setNodes(scaledProblem.getNodes() * NODE_SCALE)

        otherProblem.solve()
        scaledProblem.updateJacobian()

        difference = (
            getJacobianArrays(scaledProblem)[0] - getJacobianArrays(otherProblem)[0]
        )
        self.assertGreater(np.linalg.norm(difference), 0.0)

    def test_interleaved_solves_keep_their_own_factorizations(self):
        """
        Given two solved linear problems on one assembler,
        when the second is solved between two solves of the first,
        then the first problem's second solve neither reassembles nor refactors.
        """
        firstProblem = makeProblem(isNonlinear=False)
        secondProblem = makeProblem(isNonlinear=False)
        firstProblem.solve()
        secondProblem.solve()

        with countExpensiveCalls(firstProblem) as counts:
            firstProblem.solve()
        self.assertEqual(counts.numAssemblies, 0)
        self.assertEqual(counts.numFactorizations, 0)


class GetJacobianTest(unittest.TestCase):
    """Tests for getJacobian returning the Jacobian as last assembled."""

    N_PROCS = 1

    def test_get_jacobian_does_not_update(self):
        """
        Given a solved linear problem with a pending Jacobian update (new design variables),
        when getJacobian is called,
        then nothing is assembled or factored and the returned matrix equals the one from before the change.
        """
        problem = makeProblem(isNonlinear=False)
        problem.solve()
        jacobianBefore = getJacobianArrays(problem)
        problem.setDesignVars(problem.getDesignVars() * DV_SCALE)

        with countExpensiveCalls(problem) as counts:
            jacobianAfter = getJacobianArrays(problem)

        self.assertEqual(counts.numAssemblies, 0)
        self.assertEqual(counts.numFactorizations, 0)
        for blockBefore, blockAfter in zip(jacobianBefore, jacobianAfter, strict=True):
            np.testing.assert_array_equal(blockAfter, blockBefore)


if __name__ == "__main__":
    unittest.main()
