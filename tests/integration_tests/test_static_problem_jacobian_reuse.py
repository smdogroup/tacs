"""
Tests for when a StaticProblem reassembles its Jacobian (stiffness matrix) and refactors its preconditioner.

Assembling the Jacobian and factoring the preconditioner are the most expensive steps of a static solve, so a
StaticProblem should only redo them when something that affects the Jacobian has changed.
The tests observe this by counting calls to `assembler.assembleJacobian` and `PC.factor`, never by reading the
problem's private flags.
The update rules are encoded once, in the EVENTS table below, which drives both the generated per-event tests and the
Hypothesis state machines.
"""

import contextlib
import dataclasses
import functools
import itertools
import os
import unittest
from collections.abc import Callable
from unittest import mock

import numpy as np
from hypothesis import settings
from hypothesis.stateful import RuleBasedStateMachine, rule
from mpi4py import MPI
from pyNastran.bdf.bdf import read_bdf

from tacs import constitutive, elements, functions, pytacs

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
GRAVITY_DIRECTION = np.array([0.0, 0.0, -1.0])
INERTIAL_ACCELERATION = ACCELERATION * GRAVITY_DIRECTION
# Angular velocity used for centrifugal loads, about the origin
OMEGA = np.array([0.0, 0.0, 1.0])
SHELL_THICKNESS = 0.01
# Traction applied to the plate, in the global frame
TRACTION = np.array([0.0, 0.0, PRESSURE])
# Nastran IDs of the debug plate's elements, and of a free node to apply a point load at
ELEMENT_IDS = [1, 2, 3, 4]
FREE_NODE_ID = 9
# Unit force in z for a 6-DOF shell node
UNIT_Z_FORCE = np.array([0.0, 0.0, 1.0, 0.0, 0.0, 0.0])
# Factor applied to a problem's node coordinates to give it a different Jacobian
NODE_SCALE = 1.1
# Factor applied to the design variables (shell thicknesses) to give a problem a different Jacobian
DV_SCALE = 1.01
# Value of every state set by the setVariables event, small so the nonlinear problem stays close to linear
STATE_PERTURBATION = 1.0e-4
# Load scales used by the load scale events: the new value is LOAD_SCALE_A unless that is already the current value
LOAD_SCALE_A = 0.5
LOAD_SCALE_B = 1.0
# Load scale that is never the problem's own, for evaluating the residual somewhere else
OTHER_LOAD_SCALE = 2.5

# Gives every problem created by makeProblem a unique name
problemCounter = itertools.count()


@functools.cache
def makeFeaAssembler(isNonlinear):
    """Create (once per element type) a pyTACS assembler for the debug plate with a GRAV load set added."""
    bdfInfo = read_bdf(BDF_FILE, xref=False, debug=False)
    bdfInfo.add_grav(BDF_GRAV_LOAD_ID, ACCELERATION, GRAVITY_DIRECTION)
    feaAssembler = pytacs.pyTACS(bdfInfo, comm=MPI.COMM_WORLD)

    # Linear or nonlinear isotropic aluminium shells
    shellClass = elements.Quad4NonlinearShell if isNonlinear else elements.Quad4Shell

    def elemCallBack(dvNum, compID, compDescript, elemDescripts, globalDVs, **kwargs):
        prop = constitutive.MaterialProperties(rho=2800.0, E=70e9, nu=0.3, ys=400e6)
        con = constitutive.IsoShellConstitutive(prop, t=SHELL_THICKNESS, tNum=dvNum)
        transform = elements.ShellRefAxisTransform(np.array([0.0, 1.0, 0.0]))
        return shellClass(transform, con)

    feaAssembler.initialize(elemCallBack)
    return feaAssembler


def makeProblem(isNonlinear):
    """Create a new static problem on the shared assembler, with a pressure load on the whole plate."""
    feaAssembler = makeFeaAssembler(isNonlinear)
    problem = feaAssembler.createStaticProblem(f"problem{next(problemCounter)}")
    problem.addPressureToComponents(feaAssembler.selectCompIDs(), PRESSURE)
    # A function, so that evalFunctionsSens has an adjoint to solve
    problem.addFunction("mass", functions.StructuralMass)
    if isNonlinear:
        # Make the nonlinear solver refactor the preconditioner every time it reassembles the Jacobian, so whether the
        # PC is out of date after a solve is predictable. Lagging the PC behind K is legitimate, and the problem still
        # flags it, but the tests' model of what is out of date can't predict when the solver chooses to do it.
        problem.nonlinearSolver.innerSolver.setOption("MaxLinIters", -1)
    return problem


@dataclasses.dataclass
class ExpensiveCallCounts:
    """Number of Jacobian assemblies and preconditioner factorizations made inside a countExpensiveCalls block."""

    numAssemblies: int = 0
    numFactorizations: int = 0


class CallCountingProxy:
    """Forwards every attribute to a target object, counting calls to one of its methods.

    Used instead of a MagicMock with wraps=, which records every attribute access and call and made the state machines
    several times slower.
    """

    def __init__(self, target, countedMethodName):
        self._target = target
        self._countedMethodName = countedMethodName
        self.callCount = 0

    def __getattr__(self, name):
        attribute = getattr(self._target, name)
        if name != self._countedMethodName:
            return attribute

        def countedMethod(*args, **kwargs):
            self.callCount += 1
            return attribute(*args, **kwargs)

        return countedMethod


@contextlib.contextmanager
def countExpensiveCalls(problem):
    """Count the problem's Jacobian assemblies and preconditioner factorizations made inside the block.

    The assembler and preconditioner are wrapped, not replaced, so every call still does its real work.
    The counts are filled in when the block exits.
    """
    counts = ExpensiveCallCounts()
    assembler = CallCountingProxy(problem.assembler, "assembleJacobian")
    pc = CallCountingProxy(problem.PC, "factor")
    with (
        mock.patch.object(problem, "assembler", assembler),
        mock.patch.object(problem, "PC", pc),
    ):
        yield counts
    counts.numAssemblies = assembler.callCount
    counts.numFactorizations = pc.callCount


def makeUpToDateProblem(isNonlinear):
    """Create a loaded, solved, problem with up to date stiffness matrix and preconditioner."""
    problem = makeProblem(isNonlinear)
    problem.solve()
    problem.updateJacobian()
    problem.updatePreconditioner()
    return problem


def makeStaleJacobianProblem(isNonlinear):
    """Create a solved problem whose K and PC were up to date until its design variables changed."""
    problem = makeUpToDateProblem(isNonlinear)
    problem.setDesignVars(problem.getDesignVars() * DV_SCALE)
    return problem


def getJacobianArrays(problem):
    """Return the problem's Jacobian blocks as dense arrays."""
    return [block.toarray() for block in problem.getJacobian()]


def makeStateArray(problem, value):
    """Return an array the size of the problem's state vector, filled with value."""
    return np.full(problem.getNumVariables(), value, dtype=problem.dtype)


def getAllCompIDs(problem):
    """Return the IDs of every component in the problem's mesh."""
    return makeFeaAssembler(problem.isNonlinear).selectCompIDs()


# ==============================================================================
# One-off tests
# ==============================================================================
# Tests that check certain special situations not covered by the single-event tests below
class RepeatedSolveTest(unittest.TestCase):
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
        self.assertEqual(counts, ExpensiveCallCounts())


class GetResidualLoadScaleTest(unittest.TestCase):
    """Tests for evaluating the residual at a load scale other than the problem's own."""

    def test_explicit_load_scale_matches_set_load_scale(self):
        """
        Given a solved linear problem,
        when getResidual is called with an explicit loadScale, writing into a TACS Vec and into a numpy array,
        then both results equal the residual computed after setLoadScale to that value,
        and the problem's own load scale is unchanged.
        """
        problem = makeProblem(isNonlinear=False)
        problem.setLoadScale(LOAD_SCALE_A)
        problem.solve()

        resVec = problem.assembler.createVec()
        resArray = makeStateArray(problem, 0.0)
        problem.getResidual(res=resVec, loadScale=OTHER_LOAD_SCALE)
        problem.getResidual(res=resArray, loadScale=OTHER_LOAD_SCALE)
        self.assertEqual(problem.getLoadScale(), LOAD_SCALE_A)

        problem.setLoadScale(OTHER_LOAD_SCALE)
        referenceArray = makeStateArray(problem, 0.0)
        problem.getResidual(res=referenceArray)

        np.testing.assert_allclose(resVec.getArray(), referenceArray)
        np.testing.assert_allclose(resArray, referenceArray)


class SharedAssemblerTest(unittest.TestCase):
    """Tests for problems that share one assembler, each with its own Jacobian and preconditioner."""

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
        self.assertEqual(counts, ExpensiveCallCounts())


class GetJacobianTest(unittest.TestCase):
    """Tests for getJacobian returning the Jacobian as last assembled."""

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

        self.assertEqual(counts, ExpensiveCallCounts())
        for blockBefore, blockAfter in zip(jacobianBefore, jacobianAfter, strict=True):
            np.testing.assert_array_equal(blockAfter, blockBefore)


# ==============================================================================
# Define static problem events
# ==============================================================================
# Each event object is a thing that can happen to a StaticProblem, and whether it should or should not result in the
# stiffness matrix (Jacobian) or preconditioner being marked out of date, or being reassembled/refactored.


@dataclasses.dataclass(frozen=True)
class Event:
    """Something done to a StaticProblem, and how it should interact with the Jacobian (K) and preconditioner (PC).

    The flags encode which events mark K out of date, and which events recompute K or the PC when they are out of date.
    """

    # Short name, used for generated test names and in failure messages
    name: str
    # Completes "when ...", e.g. "setLoadScale is called with a new value"
    description: str
    apply: Callable
    # K's inputs are split in two: the problem setup (design variables, nodes, load scale and loads applied through
    # auxiliary elements), which K depends on for every problem, and the state, which K depends on only for a
    # nonlinear problem
    isChangingProblemSetup: bool = False
    isChangingState: bool = False
    isUpdatingJacobian: bool = False
    isUpdatingPreconditioner: bool = False

    def isMarkingJacobianStale(self, isNonlinear):
        """Whether the event changes one of K's inputs for a linear or nonlinear problem, marking K out of date."""
        return self.isChangingProblemSetup or (isNonlinear and self.isChangingState)

    def isVariableWorkSolve(self, isNonlinear):
        """Whether the event is a nonlinear solve, whose number of Newton iterations (and so updates) is not
        predictable. These are the events that both change the state and update K.
        """
        return isNonlinear and self.isChangingState and self.isUpdatingJacobian


EVENTS = [
    # ---- Inputs to the Jacobian ----
    Event(
        "setDesignVars",
        "setDesignVars is called",
        lambda problem: problem.setDesignVars(
            makeFeaAssembler(problem.isNonlinear).getOrigDesignVars() * DV_SCALE
        ),
        isChangingProblemSetup=True,
    ),
    Event(
        "setNodes",
        "setNodes is called",
        lambda problem: problem.setNodes(
            makeFeaAssembler(problem.isNonlinear).getOrigNodes() * NODE_SCALE
        ),
        isChangingProblemSetup=True,
    ),
    Event(
        "setLoadScaleToNewValue",
        "setLoadScale is called with a new value",
        lambda problem: problem.setLoadScale(
            LOAD_SCALE_A if problem.getLoadScale() != LOAD_SCALE_A else LOAD_SCALE_B
        ),
        isChangingProblemSetup=True,
    ),
    Event(
        "setLoadScaleToCurrentValue",
        "setLoadScale is called with the current value",
        lambda problem: problem.setLoadScale(problem.getLoadScale()),
    ),
    Event(
        "setVariables",
        "setVariables is called",
        lambda problem: problem.setVariables(
            makeStateArray(problem, STATE_PERTURBATION)
        ),
        isChangingState=True,
    ),
    Event(
        "zeroVariables",
        "zeroVariables is called",
        lambda problem: problem.zeroVariables(),
        isChangingState=True,
    ),
    # ---- Loads applied through auxiliary elements ----
    # These can contribute to the Jacobian if the loads depend on the state
    Event(
        "addTractionToComponents",
        "a traction is added to components",
        lambda problem: problem.addTractionToComponents(
            getAllCompIDs(problem), TRACTION
        ),
        isChangingProblemSetup=True,
    ),
    Event(
        "addTractionToElements",
        "a traction is added to elements",
        lambda problem: problem.addTractionToElements(
            ELEMENT_IDS, TRACTION, nastranOrdering=True
        ),
        isChangingProblemSetup=True,
    ),
    Event(
        "addPressureToComponents",
        "a pressure is added to components",
        lambda problem: problem.addPressureToComponents(
            getAllCompIDs(problem), PRESSURE
        ),
        isChangingProblemSetup=True,
    ),
    Event(
        "addPressureToElements",
        "a pressure is added to elements",
        lambda problem: problem.addPressureToElements(
            ELEMENT_IDS, PRESSURE, nastranOrdering=True
        ),
        isChangingProblemSetup=True,
    ),
    Event(
        "addInertialLoad",
        "an inertial load is added",
        lambda problem: problem.addInertialLoad(INERTIAL_ACCELERATION),
        isChangingProblemSetup=True,
    ),
    Event(
        "addCentrifugalLoad",
        "a centrifugal load is added",
        lambda problem: problem.addCentrifugalLoad(OMEGA, np.zeros(3)),
        isChangingProblemSetup=True,
    ),
    Event(
        "addLoadFromBDF",
        "a load set is added from the BDF",
        lambda problem: problem.addLoadFromBDF(BDF_GRAV_LOAD_ID),
        isChangingProblemSetup=True,
    ),
    Event(
        "zeroLoads",
        "all loads are removed",
        lambda problem: problem.zeroLoads(),
        isChangingProblemSetup=True,
    ),
    # ---- Fixed loads, which never enter the Jacobian ----
    Event(
        "addLoadToNodes",
        "a fixed point load is added",
        lambda problem: problem.addLoadToNodes(
            FREE_NODE_ID, UNIT_Z_FORCE, nastranOrdering=True
        ),
    ),
    Event(
        "addLoadToComponents",
        "a fixed load is spread over components",
        lambda problem: problem.addLoadToComponents(
            getAllCompIDs(problem), UNIT_Z_FORCE
        ),
    ),
    Event(
        "addLoadToRHS",
        "a fixed load is added to the right hand side",
        lambda problem: problem.addLoadToRHS(makeStateArray(problem, 1.0)),
    ),
    # ---- Solves, which use K and the PC ----
    # A solve changes the state, so on a nonlinear problem it leaves K out of date for the next update.
    Event(
        "solve",
        "solve is called",
        lambda problem: problem.solve(),
        isChangingState=True,
        isUpdatingJacobian=True,
        isUpdatingPreconditioner=True,
    ),
    Event(
        "solveWithFext",
        "solve is called with an external force",
        lambda problem: problem.solve(Fext=makeStateArray(problem, 1.0)),
        isChangingState=True,
        isUpdatingJacobian=True,
        isUpdatingPreconditioner=True,
    ),
    Event(
        "solveForward",
        "solveForward is called",
        lambda problem: problem.solveForward(
            makeStateArray(problem, 1.0), makeStateArray(problem, 0.0)
        ),
        isUpdatingJacobian=True,
        isUpdatingPreconditioner=True,
    ),
    Event(
        "solveAdjoint",
        "solveAdjoint is called",
        lambda problem: problem.solveAdjoint(
            makeStateArray(problem, 1.0), makeStateArray(problem, 0.0)
        ),
        isUpdatingJacobian=True,
        isUpdatingPreconditioner=True,
    ),
    Event(
        "evalFunctionsSens",
        "evalFunctionsSens is called",
        lambda problem: problem.evalFunctionsSens({}),
        isUpdatingJacobian=True,
        isUpdatingPreconditioner=True,
    ),
    Event(
        "updateJacobian",
        "updateJacobian is called",
        lambda problem: problem.updateJacobian(),
        isUpdatingJacobian=True,
    ),
    Event(
        "updatePreconditioner",
        "updatePreconditioner is called",
        lambda problem: problem.updatePreconditioner(),
        isUpdatingPreconditioner=True,
    ),
    # ---- Evaluations, which use neither ----
    Event(
        "evalFunctions",
        "evalFunctions is called",
        lambda problem: problem.evalFunctions({}),
    ),
    Event(
        "getJacobian",
        "getJacobian is called",
        lambda problem: problem.getJacobian(),
    ),
    Event(
        "getResidual",
        "getResidual is called",
        lambda problem: problem.getResidual(makeStateArray(problem, 0.0)),
    ),
    Event(
        "getResidualAtOtherLoadScale",
        "getResidual is called at a load scale other than the problem's",
        lambda problem: problem.getResidual(
            makeStateArray(problem, 0.0), loadScale=OTHER_LOAD_SCALE
        ),
    ),
    Event(
        "getResidualWithFext",
        "getResidual is called with an external force",
        lambda problem: problem.getResidual(
            makeStateArray(problem, 0.0), Fext=makeStateArray(problem, 1.0)
        ),
    ),
    Event(
        "getForces",
        "getForces is called",
        lambda problem: problem.getForces(
            makeStateArray(problem, 0.0), makeStateArray(problem, 0.0)
        ),
    ),
    Event(
        "getForcesWithFext",
        "getForces is called with an external force",
        lambda problem: problem.getForces(
            makeStateArray(problem, 0.0),
            makeStateArray(problem, 0.0),
            Fext=makeStateArray(problem, 1.0),
        ),
    ),
    # ---- Options ----
    Event(
        "setTolerance",
        "the absolute linear solver tolerance is set",
        lambda problem: problem.setOption("L2Convergence", 1e-12),
    ),
    Event(
        "setRelativeTolerance",
        "the relative linear solver tolerance is set",
        lambda problem: problem.setOption("L2ConvergenceRel", 1e-10),
    ),
    Event(
        "setPrintTiming",
        "the printTiming option is set",
        lambda problem: problem.setOption("printTiming", False),
    ),
    Event(
        "setPrintLevel",
        "the printLevel option is set",
        lambda problem: problem.setOption("printLevel", 0),
    ),
]


def getProblemType(isNonlinear):
    """Return "nonlinear" or "linear", for docstrings and messages."""
    return "nonlinear" if isNonlinear else "linear"


def assertAtLeastOrExactly(testCase, count, expectedCount, isAtLeast, message):
    """Assert count == expectedCount, or count >= expectedCount when isAtLeast."""
    if isAtLeast:
        testCase.assertGreaterEqual(count, expectedCount, message)
    else:
        testCase.assertEqual(count, expectedCount, message)


# ==============================================================================
# Unit test generators
# ==============================================================================
# The functions below generate are used to generate a separate unit test for each event in EVENTS, saving us from
# writing a lot of repetitive code.


def makeJacobianInvalidationTest(event, isNonlinear):
    """Generate a test that verifies whether the given event marks the Jacobian and preconditioner out of date."""
    isMarkingStale = event.isMarkingJacobianStale(isNonlinear)
    expectedCount = int(isMarkingStale)
    problemType = getProblemType(isNonlinear)

    def test(self):
        """Given an up-to-date problem,
        when the event is applied,
        then
        - updatePreconditioner() on its own does not refactor the PC,
        - the next updateJacobian() and updatePreconditioner() reassemble K and refactor the PC if this event is supposed to mark K out of date, and do neither if it is not.
        """
        problem = makeUpToDateProblem(isNonlinear)
        event.apply(problem)

        # The PC is only ever marked out of date by reassembling K, never directly by an event, so calling
        # updatePreconditioner() here should not trigger a factorization yet.
        with countExpensiveCalls(problem) as pcOnlyCounts:
            problem.updatePreconditioner()
        self.assertEqual(
            pcOnlyCounts.numFactorizations,
            0,
            f"{event.name} should not mark the PC out of date on its own on a {problemType} problem, but "
            f"updatePreconditioner() alone made {pcOnlyCounts.numFactorizations} factorization(s)",
        )

        # Now if we call updateJacobian() and then updatePreconditioner(), we should see the expected number of
        # assemblies and factorizations (1 if the event is supposed to mark K out of date).
        with countExpensiveCalls(problem) as counts:
            problem.updateJacobian()
            problem.updatePreconditioner()
        verb = "should" if isMarkingStale else "should not"
        reason = f"{event.name} {verb} mark K out of date on a {problemType} problem"
        self.assertEqual(
            counts.numAssemblies,
            expectedCount,
            f"{reason}, but the next updateJacobian() made {counts.numAssemblies} assembly(ies)",
        )
        self.assertEqual(
            counts.numFactorizations,
            expectedCount,
            f"{reason}, but the next updatePreconditioner() made {counts.numFactorizations} factorization(s)",
        )

    return test


def makeJacobianUpdateTest(event, isNonlinear):
    """Generate a test that verifies whether the given event does or doesn't reassemble the Jacobian."""
    expectedCount = int(event.isUpdatingJacobian)
    isAtLeast = event.isVariableWorkSolve(isNonlinear)
    problemType = getProblemType(isNonlinear)
    outcome = "reassembles K" if event.isUpdatingJacobian else "does not reassemble K"

    def test(self):
        """Given a problem whose K is out of date,
        when the event is applied,
        then K is reassembled if this event is supposed to update K, and not if it is not.
        A nonlinear solve may take several Newton iterations, so it must reassemble K at least once.
        """
        problem = makeStaleJacobianProblem(isNonlinear)
        with countExpensiveCalls(problem) as counts:
            event.apply(problem)
        expectation = f"at least {expectedCount}" if isAtLeast else f"{expectedCount}"
        assertAtLeastOrExactly(
            self,
            counts.numAssemblies,
            expectedCount,
            isAtLeast,
            f"on a {problemType} problem whose K is out of date, {event.name} should make {expectation} "
            f"assembly(ies) (it {outcome}), but it made {counts.numAssemblies}",
        )

    return test


def makePreconditionerUpdateTest(event, isNonlinear):
    """Generate a test that verifies whether the given event does or doesn't refactor the preconditioner."""
    expectedCount = int(event.isUpdatingPreconditioner)
    isAtLeast = event.isVariableWorkSolve(isNonlinear)
    problemType = getProblemType(isNonlinear)

    def test(self):
        """Given a problem whose K is current but whose PC is out of date,
        when the event is applied,
        then the PC is refactored if this event is supposed to update the PC, and not if it is not.
        A nonlinear solve may take several Newton iterations, so it must refactor the PC at least once.
        """
        problem = makeStaleJacobianProblem(isNonlinear)
        problem.updateJacobian()
        with countExpensiveCalls(problem) as counts:
            event.apply(problem)
        verb = "should" if event.isUpdatingPreconditioner else "should not"
        assertAtLeastOrExactly(
            self,
            counts.numFactorizations,
            expectedCount,
            isAtLeast,
            f"{event.name} {verb} refactor an out-of-date PC on a {problemType} problem, "
            f"but it made {counts.numFactorizations} factorizations",
        )

    return test


def addEventTests(testClass, isNonlinear, makeTest):
    """Add a test_<event name> method to testClass for every event in EVENTS.

    makeTest(event, isNonlinear) returns the test function.
    """
    for event in EVENTS:
        testFunction = makeTest(event, isNonlinear)
        testFunction.__name__ = f"test_{event.name}"
        setattr(testClass, testFunction.__name__, testFunction)


# ==============================================================================
# Single event unit test cases
# ==============================================================================
# Here we generate a separate unit test for each event in EVENTS, for both linear and nonlinear problems.


class LinearInvalidationTest(unittest.TestCase):
    """Whether each event marks the Jacobian and preconditioner of a linear problem out of date."""


addEventTests(LinearInvalidationTest, False, makeJacobianInvalidationTest)


class NonlinearInvalidationTest(unittest.TestCase):
    """Whether each event marks the Jacobian and preconditioner of a nonlinear problem out of date."""


addEventTests(NonlinearInvalidationTest, True, makeJacobianInvalidationTest)


class LinearJacobianUpdateTest(unittest.TestCase):
    """Whether each event reassembles the out-of-date Jacobian of a linear problem."""


addEventTests(LinearJacobianUpdateTest, False, makeJacobianUpdateTest)


class NonlinearJacobianUpdateTest(unittest.TestCase):
    """Whether each event reassembles the out-of-date Jacobian of a nonlinear problem."""


addEventTests(NonlinearJacobianUpdateTest, True, makeJacobianUpdateTest)


class LinearPreconditionerUpdateTest(unittest.TestCase):
    """Whether each event refactors the out-of-date preconditioner of a linear problem."""


addEventTests(LinearPreconditionerUpdateTest, False, makePreconditionerUpdateTest)


class NonlinearPreconditionerUpdateTest(unittest.TestCase):
    """Whether each event refactors the out-of-date preconditioner of a nonlinear problem."""


addEventTests(NonlinearPreconditionerUpdateTest, True, makePreconditionerUpdateTest)


# ==============================================================================
# Random event sequence tests
# ==============================================================================
# Hypothesis settings for both state machine test cases
MACHINE_SETTINGS = settings(
    max_examples=200,
    stateful_step_count=30,
    deadline=None,
    derandomize=True,
    database=None,
)


class StaticJacobianReuseMachine(RuleBasedStateMachine):
    """Check that random sequences of events assemble the Jacobian (K) and factor the preconditioner (PC) exactly when
    the update rules say they should.

    There is one rule per row of EVENTS. Each rule counts the assemblies and factorizations its event makes, checks
    them against a model of whether K and the PC are out of date, then updates the model from the event's flags.
    The model keeps the names of the events that put K and the PC out of date, so a failure says which event was
    mishandled.
    """

    isNonlinear = False

    def __init__(self):
        super().__init__()
        self.problem = makeProblem(self.isNonlinear)
        # Names of the events since the last update that should have marked K or the PC out of date
        self.jacobianStaleEvents = ["new problem"]
        self.pcStaleEvents = ["new problem"]
        # Names of all events since K or the PC was last updated, for reporting unnecessary updates
        self.eventsSinceJacobianUpdate = []
        self.eventsSincePcUpdate = []

    def applyEvent(self, event):
        """Apply the event, check its assemblies and factorizations against the model, then update the model."""
        isAssemblyExpected = (
            event.isUpdatingJacobian and len(self.jacobianStaleEvents) > 0
        )
        # Reassembling K always puts the PC out of date
        pcStaleReasons = list(self.pcStaleEvents)
        if isAssemblyExpected:
            pcStaleReasons.append(f"K reassembled by {event.name}")
        isFactorizationExpected = (
            event.isUpdatingPreconditioner and len(pcStaleReasons) > 0
        )

        with countExpensiveCalls(self.problem) as counts:
            event.apply(self.problem)

        self.assertUpdatesMatchModel(
            event, counts, isAssemblyExpected, isFactorizationExpected, pcStaleReasons
        )
        self.updateModel(
            event, isAssemblyExpected, isFactorizationExpected, pcStaleReasons
        )

    def assertUpdatesMatchModel(
        self, event, counts, isAssemblyExpected, isFactorizationExpected, pcStaleReasons
    ):
        """Assert the event's assemblies and factorizations match the model, with a message naming the cause."""
        expectedAssemblies = int(isAssemblyExpected)
        expectedFactorizations = int(isFactorizationExpected)
        isAtLeast = event.isVariableWorkSolve(self.isNonlinear)
        problems = []
        if counts.numAssemblies < expectedAssemblies:
            problems.append(
                f"{event.name} did not reassemble K, but these events since K was last assembled should have "
                f"marked it out of date: {', '.join(self.jacobianStaleEvents)}"
            )
        elif counts.numAssemblies > expectedAssemblies and not isAtLeast:
            problems.append(
                f"{event.name} made {counts.numAssemblies} assemblies, expected {expectedAssemblies}; no event since "
                f"K was last assembled should have marked it out of date: "
                f"{', '.join(self.eventsSinceJacobianUpdate) or 'none'}"
            )
        if counts.numFactorizations < expectedFactorizations:
            problems.append(
                f"{event.name} did not refactor the PC, but it should have been out of date because of: "
                f"{', '.join(pcStaleReasons)}"
            )
        elif counts.numFactorizations > expectedFactorizations and not isAtLeast:
            problems.append(
                f"{event.name} made {counts.numFactorizations} factorizations, expected {expectedFactorizations}; no "
                f"event since the PC was last factored should have marked it out of date: "
                f"{', '.join(self.eventsSincePcUpdate) or 'none'}"
            )
        assert len(problems) == 0, (
            f"{getProblemType(self.isNonlinear)} problem: " + "; ".join(problems)
        )

    def updateModel(
        self, event, isAssemblyExpected, isFactorizationExpected, pcStaleReasons
    ):
        """Update the model of what should be out of date after an event."""
        if isAssemblyExpected:
            self.jacobianStaleEvents = []
            self.eventsSinceJacobianUpdate = []
        else:
            self.eventsSinceJacobianUpdate.append(event.name)
        if isFactorizationExpected:
            self.pcStaleEvents = []
            self.eventsSincePcUpdate = []
        else:
            self.pcStaleEvents = pcStaleReasons
            self.eventsSincePcUpdate.append(event.name)

        if event.isMarkingJacobianStale(self.isNonlinear):
            self.jacobianStaleEvents.append(event.name)


def makeEventRule(event):
    """Make a state machine rule that applies the event."""

    def eventRule(self):
        self.applyEvent(event)

    eventRule.__name__ = event.name
    eventRule.__doc__ = f"Apply the {event.name} event: {event.description}."
    return rule()(eventRule)


# This effectively adds an @rule()-decorated method to StaticJacobianReuseMachine for each event in EVENTS, so that
# Hypothesis can generate random sequences of events.
for machineEvent in EVENTS:
    setattr(StaticJacobianReuseMachine, machineEvent.name, makeEventRule(machineEvent))


class NonlinearStaticJacobianReuseMachine(StaticJacobianReuseMachine):
    """The same update rules checked on a geometrically nonlinear problem, whose Jacobian depends on the state."""

    isNonlinear = True


class RandomEventSequenceTest:
    """Mixin that runs a state machine's TestCase with the shared settings, under a name testflo collects."""

    settings = MACHINE_SETTINGS

    def test_random_event_sequences(self):
        """Assert that random sequences of StaticProblem calls assemble and factor exactly when the update rules say
        they should.

        Hypothesis names the state machine's test method runTest, which testflo does not collect, so this method runs
        it under a name testflo finds.
        """
        self.runTest()


class TestLinearJacobianReuse(
    RandomEventSequenceTest, StaticJacobianReuseMachine.TestCase
):
    """Run random event sequences on a linear problem against the update rules."""


class TestNonlinearJacobianReuse(
    RandomEventSequenceTest, NonlinearStaticJacobianReuseMachine.TestCase
):
    """Run random event sequences on a nonlinear problem against the update rules."""


if __name__ == "__main__":
    unittest.main()
