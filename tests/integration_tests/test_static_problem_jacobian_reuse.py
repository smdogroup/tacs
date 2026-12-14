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
from hypothesis import settings
from hypothesis import strategies as st
from hypothesis.stateful import RuleBasedStateMachine, rule
from mpi4py import MPI
from pyNastran.bdf.bdf import read_bdf

from tacs import constitutive, elements, pytacs

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
BDF_FILE = os.path.join(BASE_DIR, "./input_files/debug_plate.bdf")

# Load set ID of the GRAV card added to the mesh so addLoadFromBDF has something to read
BDF_GRAV_LOAD_ID = 1
# The loads below are kept small so that, even after the state machine has added them many times, the nonlinear
# problem deflects only slightly and its solves stay cheap
# Magnitude of the pressure (and traction) loads applied to the plate
PRESSURE = 1.0
# Acceleration used for inertial loads, both directly and through the BDF GRAV card
ACCELERATION = 1.0e-2
INERTIAL_ACCELERATION = np.array([0.0, 0.0, -ACCELERATION])
# Angular velocity used for centrifugal loads, about the origin
OMEGA = np.array([0.0, 0.0, 1.0])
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
    bdfInfo.add_grav(BDF_GRAV_LOAD_ID, ACCELERATION, [0.0, 0.0, -1.0])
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


# Traction applied to the plate, in the global frame
TRACTION = np.array([0.0, 0.0, PRESSURE])
# Perturbation added to every state to give a nonlinear problem a different Jacobian
STATE_PERTURBATION = 1.0e-4
# Nastran IDs of the debug plate's elements, and of a free node to apply a point load at
ELEMENT_IDS = [1, 2, 3, 4]
FREE_NODE_ID = 9
# Unit force in z for a 6-DOF shell node
UNIT_Z_FORCE = np.array([0.0, 0.0, 1.0, 0.0, 0.0, 0.0])


class JacobianReuseMachine(RuleBasedStateMachine):
    """Check that a StaticProblem assembles its Jacobian and factors its preconditioner exactly when needed.

    The machine keeps a model of whether the problem's Jacobian (K) and preconditioner (PC) are out of date.
    Rules that change the problem update the model, and rules that need K and the PC compare the real number of
    assemblies and factorizations against it.
    """

    isNonlinear = False

    def __init__(self):
        super().__init__()
        self.problem = makeProblem(self.isNonlinear)
        self.compIDs = makeFeaAssembler(self.isNonlinear).selectCompIDs()
        # setNodes alternates between scaling the nodes up and down so the geometry stays bounded
        self.nodeScale = NODE_SCALE
        # A freshly created problem has not yet assembled K or factored the PC for its own inputs
        self.isJacobianStale = True
        self.isPcStale = True

    def makeStateArray(self, value):
        """Return an array the size of the problem's state vector, filled with value."""
        return np.full(self.problem.getNumVariables(), value, dtype=self.problem.dtype)

    def makeFext(self, hasFext):
        """Return an external force array of ones, or None."""
        return self.makeStateArray(1.0) if hasFext else None

    def assertCounts(self, counts):
        """Check the counts from a call that needs current K and PC against the model, then mark both current."""
        assert counts.numAssemblies == int(self.isJacobianStale), (
            f"{counts.numAssemblies} assemblies, expected {int(self.isJacobianStale)}"
        )
        expectedFactorizations = int(self.isJacobianStale or self.isPcStale)
        assert counts.numFactorizations == expectedFactorizations, (
            f"{counts.numFactorizations} factorizations, expected {expectedFactorizations}"
        )
        self.isJacobianStale = False
        self.isPcStale = False

    # ---- Changes that mark K out of date ----

    @rule()
    def setDesignVars(self):
        """Changing the design variables marks K out of date."""
        self.problem.setDesignVars(self.problem.getDesignVars() * DV_SCALE)
        self.isJacobianStale = True

    @rule()
    def setNodes(self):
        """Changing the node coordinates marks K out of date."""
        self.problem.setNodes(self.problem.getNodes() * self.nodeScale)
        self.nodeScale = 1.0 / self.nodeScale
        self.isJacobianStale = True

    @rule(isNewValue=st.booleans())
    def setLoadScale(self, isNewValue):
        """Setting a different load scale marks K out of date, setting the current one does not."""
        currentScale = self.problem.getLoadScale()
        if isNewValue:
            newScale = 0.5 if currentScale != 0.5 else 1.0
        else:
            newScale = currentScale
        self.problem.setLoadScale(newScale)
        self.isJacobianStale = self.isJacobianStale or isNewValue

    @rule()
    def addTractionToComponents(self):
        """Adding a traction to components marks K out of date."""
        self.problem.addTractionToComponents(self.compIDs, TRACTION)
        self.isJacobianStale = True

    @rule()
    def addTractionToElements(self):
        """Adding a traction to elements marks K out of date."""
        self.problem.addTractionToElements(ELEMENT_IDS, TRACTION, nastranOrdering=True)
        self.isJacobianStale = True

    @rule()
    def addPressureToComponents(self):
        """Adding a pressure to components marks K out of date."""
        self.problem.addPressureToComponents(self.compIDs, PRESSURE)
        self.isJacobianStale = True

    @rule()
    def addPressureToElements(self):
        """Adding a pressure to elements marks K out of date."""
        self.problem.addPressureToElements(ELEMENT_IDS, PRESSURE, nastranOrdering=True)
        self.isJacobianStale = True

    @rule()
    def addInertialLoad(self):
        """Adding an inertial load marks K out of date."""
        self.problem.addInertialLoad(INERTIAL_ACCELERATION)
        self.isJacobianStale = True

    @rule()
    def addCentrifugalLoad(self):
        """Adding a centrifugal load marks K out of date."""
        self.problem.addCentrifugalLoad(OMEGA, np.zeros(3))
        self.isJacobianStale = True

    @rule()
    def addLoadFromBDF(self):
        """Adding a load set from the BDF marks K out of date."""
        self.problem.addLoadFromBDF(BDF_GRAV_LOAD_ID)
        self.isJacobianStale = True

    @rule()
    def zeroLoads(self):
        """Removing all loads marks K out of date."""
        self.problem.zeroLoads()
        self.isJacobianStale = True

    @rule()
    def setVariables(self):
        """Changing the state marks K out of date only for a nonlinear problem."""
        self.problem.setVariables(self.problem.getVariables() + STATE_PERTURBATION)
        self.isJacobianStale = self.isJacobianStale or self.isNonlinear

    @rule()
    def zeroVariables(self):
        """Zeroing the state marks K out of date only for a nonlinear problem."""
        self.problem.zeroVariables()
        self.isJacobianStale = self.isJacobianStale or self.isNonlinear

    @rule(subSpaceSize=st.sampled_from([10, 15]))
    def rebuildSolver(self, subSpaceSize):
        """Changing an option that rebuilds the solver marks both K and the PC out of date."""
        self.problem.setOption("subSpaceSize", subSpaceSize)
        self.isJacobianStale = True
        self.isPcStale = True

    # ---- Calls that leave K and the PC as they are ----

    @rule(loadScale=st.sampled_from([None, 0.0, 1.0, 2.5]), hasFext=st.booleans())
    def getResidual(self, loadScale, hasFext):
        """Evaluating the residual, at any load scale and with or without Fext, does not mark K out of date."""
        res = self.makeStateArray(0.0)
        self.problem.getResidual(res, Fext=self.makeFext(hasFext), loadScale=loadScale)

    @rule(hasFext=st.booleans())
    def getForces(self, hasFext):
        """Computing the internal and external forces does not mark K out of date."""
        externalForce = self.makeStateArray(0.0)
        internalForce = self.makeStateArray(0.0)
        self.problem.getForces(
            externalForce, internalForce, Fext=self.makeFext(hasFext)
        )

    @rule()
    def addLoadToNodes(self):
        """Adding a fixed point load does not mark K out of date."""
        self.problem.addLoadToNodes(FREE_NODE_ID, UNIT_Z_FORCE, nastranOrdering=True)

    @rule()
    def addLoadToComponents(self):
        """Adding a fixed load spread over components does not mark K out of date."""
        self.problem.addLoadToComponents(self.compIDs, UNIT_Z_FORCE)

    @rule()
    def addLoadToRHS(self):
        """Adding a fixed load directly to the right hand side does not mark K out of date."""
        self.problem.addLoadToRHS(self.makeStateArray(1.0))

    @rule(
        option=st.sampled_from(
            [
                ("L2Convergence", 1e-12),
                ("L2ConvergenceRel", 1e-10),
                ("printTiming", False),
                ("printLevel", 0),
            ]
        )
    )
    def setNonRebuildingOption(self, option):
        """Changing a tolerance or output option does not rebuild the solver, so K and the PC stay as they are."""
        self.problem.setOption(*option)

    # ---- Calls that need K and the PC, and so check the counts ----

    @rule()
    def updateJacobianOnly(self):
        """Updating only K assembles it if it is out of date, never factors, and leaves the PC out of date if K changed."""
        with countExpensiveCalls(self.problem) as counts:
            self.problem.updateJacobian()
        assert counts.numAssemblies == int(self.isJacobianStale), (
            f"{counts.numAssemblies} assemblies, expected {int(self.isJacobianStale)}"
        )
        assert counts.numFactorizations == 0, (
            f"{counts.numFactorizations} factorizations, expected 0"
        )
        self.isPcStale = self.isPcStale or self.isJacobianStale
        self.isJacobianStale = False

    @rule()
    def checkUpdates(self):
        """Asking for current K and PC assembles and factors exactly when the model says they are out of date."""
        with countExpensiveCalls(self.problem) as counts:
            self.problem.updateJacobian()
            self.problem.updatePreconditioner()
        self.assertCounts(counts)

    @rule()
    def solveForward(self):
        """A forward linear solve brings K and the PC up to date, and only does the work if needed."""
        psi = self.makeStateArray(0.0)
        with countExpensiveCalls(self.problem) as counts:
            self.problem.solveForward(self.makeStateArray(1.0), psi)
        self.assertCounts(counts)

    @rule()
    def solveAdjoint(self):
        """An adjoint solve brings K and the PC up to date, and only does the work if needed."""
        phi = self.makeStateArray(0.0)
        with countExpensiveCalls(self.problem) as counts:
            self.problem.solveAdjoint(self.makeStateArray(1.0), phi)
        self.assertCounts(counts)

    @rule(hasFext=st.booleans())
    def solve(self, hasFext):
        """A linear solve updates K and the PC only if needed; a nonlinear solve changes the state, so K goes out of date."""
        if self.isNonlinear:
            # A nonlinear solve with no load at all divides by a zero reference norm in the Newton solver, a separate
            # bug, so always apply Fext to make sure the problem is loaded
            hasFext = True
        with countExpensiveCalls(self.problem) as counts:
            self.problem.solve(Fext=self.makeFext(hasFext))
        if self.isNonlinear:
            # The number of Newton iterations is not predictable, so only the end state of the model is known
            self.isJacobianStale = True
        else:
            self.assertCounts(counts)

    @rule()
    def getJacobian(self):
        """Getting the Jacobian never assembles or factors anything."""
        with countExpensiveCalls(self.problem) as counts:
            self.problem.getJacobian()
        assert counts.numAssemblies == 0, (
            f"{counts.numAssemblies} assemblies, expected 0"
        )
        assert counts.numFactorizations == 0, (
            f"{counts.numFactorizations} factorizations, expected 0"
        )


class TestLinearJacobianReuse(JacobianReuseMachine.TestCase):
    """Run random call sequences on a linear problem against the update rules."""

    N_PROCS = 1
    settings = settings(
        max_examples=200,
        stateful_step_count=30,
        deadline=None,
        derandomize=True,
        database=None,
    )

    def test_random_call_sequences(self):
        """Assert that random sequences of StaticProblem calls on a linear problem assemble and factor exactly when
        the update rules say they should.

        Hypothesis names the state machine's test method runTest, which testflo does not collect, so this method runs
        it under a name testflo finds.
        """
        self.runTest()


class NonlinearJacobianReuseMachine(JacobianReuseMachine):
    """The same update rules checked on a geometrically nonlinear problem, whose Jacobian depends on the state."""

    isNonlinear = True


class TestNonlinearJacobianReuse(NonlinearJacobianReuseMachine.TestCase):
    """Run random call sequences on a nonlinear problem against the update rules."""

    N_PROCS = 1
    settings = settings(
        max_examples=200,
        stateful_step_count=30,
        deadline=None,
        derandomize=True,
        database=None,
    )

    def test_random_call_sequences(self):
        """Assert that random sequences of StaticProblem calls on a nonlinear problem assemble and factor exactly when
        the update rules say they should.

        Hypothesis names the state machine's test method runTest, which testflo does not collect, so this method runs
        it under a name testflo finds.
        """
        self.runTest()


if __name__ == "__main__":
    unittest.main()
