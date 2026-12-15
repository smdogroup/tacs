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
from hypothesis.stateful import RuleBasedStateMachine, precondition, rule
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
INERTIAL_ACCELERATION = np.array([0.0, 0.0, -ACCELERATION])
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
# Krylov subspace size set by the event that rebuilds the solver
REBUILT_SUBSPACE_SIZE = 15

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
    # A function, so that evalFunctionsSens has an adjoint to solve
    problem.addFunction("mass", functions.StructuralMass)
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
    originalAssembler = problem.assembler
    originalPC = problem.PC
    assemblerWrapper = mock.Mock(wraps=originalAssembler)
    pcWrapper = mock.Mock(wraps=originalPC)
    problem.assembler = assemblerWrapper
    problem.PC = pcWrapper
    try:
        yield counts
    finally:
        counts.numAssemblies = assemblerWrapper.assembleJacobian.call_count
        counts.numFactorizations = pcWrapper.factor.call_count
        # Rebuilding the solver inside the block replaces the PC, so only put back what is still wrapped
        if problem.assembler is assemblerWrapper:
            problem.assembler = originalAssembler
        if problem.PC is pcWrapper:
            problem.PC = originalPC


def makeUpToDateProblem(isNonlinear):
    """Create a loaded problem, solve it, then bring its Jacobian and preconditioner up to date."""
    problem = makeProblem(isNonlinear)
    problem.solve()
    problem.updateJacobian()
    problem.updatePreconditioner()
    return problem


def makeStateArray(problem, value):
    """Return an array the size of the problem's state vector, filled with value."""
    return np.full(problem.getNumVariables(), value, dtype=problem.dtype)


def getAllCompIDs(problem):
    """Return the IDs of every component in the problem's mesh."""
    return makeFeaAssembler(problem.isNonlinear).selectCompIDs()


def setNewLoadScale(problem):
    """Set a load scale different from the problem's current one."""
    currentScale = problem.getLoadScale()
    problem.setLoadScale(LOAD_SCALE_A if currentScale != LOAD_SCALE_A else LOAD_SCALE_B)


@dataclasses.dataclass(frozen=True)
class Event:
    """Something done to a StaticProblem, and how it should interact with the Jacobian (K) and preconditioner (PC).

    The flags encode the two update rule tables in the spec: which events mark K out of date, and which events
    recompute K or the PC when they are out of date.
    """

    # Short name, used for generated test names and in failure messages
    name: str
    # Completes "when ...", e.g. "setLoadScale is called with a new value"
    description: str
    apply: Callable
    isJacobianStaleLinear: bool = False
    isJacobianStaleNonlinear: bool = False
    # Rebuilding the solver marks both K and the PC out of date
    isRebuildingSolver: bool = False
    isUpdatingJacobian: bool = False
    isUpdatingPreconditioner: bool = False
    isAddingLoad: bool = False
    isRemovingLoads: bool = False
    # Assemblies the event makes while setting up a new solver, which leave K still marked out of date
    numSolverSetupAssemblies: int = 0

    def isMarkingJacobianStale(self, isNonlinear):
        """Whether the event marks K out of date for a linear or nonlinear problem."""
        if self.isRebuildingSolver:
            return True
        return (
            self.isJacobianStaleNonlinear if isNonlinear else self.isJacobianStaleLinear
        )


EVENTS = [
    # ---- Inputs to the Jacobian ----
    Event(
        "setDesignVars",
        "setDesignVars is called",
        lambda problem: problem.setDesignVars(
            makeFeaAssembler(problem.isNonlinear).getOrigDesignVars() * DV_SCALE
        ),
        isJacobianStaleLinear=True,
        isJacobianStaleNonlinear=True,
    ),
    Event(
        "setNodes",
        "setNodes is called",
        lambda problem: problem.setNodes(
            makeFeaAssembler(problem.isNonlinear).getOrigNodes() * NODE_SCALE
        ),
        isJacobianStaleLinear=True,
        isJacobianStaleNonlinear=True,
    ),
    Event(
        "setLoadScaleToNewValue",
        "setLoadScale is called with a new value",
        setNewLoadScale,
        isJacobianStaleLinear=True,
        isJacobianStaleNonlinear=True,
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
        isJacobianStaleNonlinear=True,
    ),
    Event(
        "zeroVariables",
        "zeroVariables is called",
        lambda problem: problem.zeroVariables(),
        isJacobianStaleNonlinear=True,
    ),
    # ---- Loads applied through auxiliary elements, which can contribute to the Jacobian ----
    Event(
        "addTractionToComponents",
        "a traction is added to components",
        lambda problem: problem.addTractionToComponents(
            getAllCompIDs(problem), TRACTION
        ),
        isJacobianStaleLinear=True,
        isJacobianStaleNonlinear=True,
        isAddingLoad=True,
    ),
    Event(
        "addTractionToElements",
        "a traction is added to elements",
        lambda problem: problem.addTractionToElements(
            ELEMENT_IDS, TRACTION, nastranOrdering=True
        ),
        isJacobianStaleLinear=True,
        isJacobianStaleNonlinear=True,
        isAddingLoad=True,
    ),
    Event(
        "addPressureToComponents",
        "a pressure is added to components",
        lambda problem: problem.addPressureToComponents(
            getAllCompIDs(problem), PRESSURE
        ),
        isJacobianStaleLinear=True,
        isJacobianStaleNonlinear=True,
        isAddingLoad=True,
    ),
    Event(
        "addPressureToElements",
        "a pressure is added to elements",
        lambda problem: problem.addPressureToElements(
            ELEMENT_IDS, PRESSURE, nastranOrdering=True
        ),
        isJacobianStaleLinear=True,
        isJacobianStaleNonlinear=True,
        isAddingLoad=True,
    ),
    Event(
        "addInertialLoad",
        "an inertial load is added",
        lambda problem: problem.addInertialLoad(INERTIAL_ACCELERATION),
        isJacobianStaleLinear=True,
        isJacobianStaleNonlinear=True,
        isAddingLoad=True,
    ),
    Event(
        "addCentrifugalLoad",
        "a centrifugal load is added",
        lambda problem: problem.addCentrifugalLoad(OMEGA, np.zeros(3)),
        isJacobianStaleLinear=True,
        isJacobianStaleNonlinear=True,
        isAddingLoad=True,
    ),
    Event(
        "addLoadFromBDF",
        "a load set is added from the BDF",
        lambda problem: problem.addLoadFromBDF(BDF_GRAV_LOAD_ID),
        isJacobianStaleLinear=True,
        isJacobianStaleNonlinear=True,
        isAddingLoad=True,
    ),
    Event(
        "zeroLoads",
        "all loads are removed",
        lambda problem: problem.zeroLoads(),
        isJacobianStaleLinear=True,
        isJacobianStaleNonlinear=True,
        isRemovingLoads=True,
    ),
    # ---- Fixed loads, which never enter the Jacobian ----
    Event(
        "addLoadToNodes",
        "a fixed point load is added",
        lambda problem: problem.addLoadToNodes(
            FREE_NODE_ID, UNIT_Z_FORCE, nastranOrdering=True
        ),
        isAddingLoad=True,
    ),
    Event(
        "addLoadToComponents",
        "a fixed load is spread over components",
        lambda problem: problem.addLoadToComponents(
            getAllCompIDs(problem), UNIT_Z_FORCE
        ),
        isAddingLoad=True,
    ),
    Event(
        "addLoadToRHS",
        "a fixed load is added to the right hand side",
        lambda problem: problem.addLoadToRHS(makeStateArray(problem, 1.0)),
        isAddingLoad=True,
    ),
    # ---- Solves, which use K and the PC ----
    Event(
        "solve",
        "solve is called",
        lambda problem: problem.solve(),
        isJacobianStaleNonlinear=True,
        isUpdatingJacobian=True,
        isUpdatingPreconditioner=True,
    ),
    Event(
        "solveWithFext",
        "solve is called with an external force",
        lambda problem: problem.solve(Fext=makeStateArray(problem, 1.0)),
        isJacobianStaleNonlinear=True,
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
    Event(
        "rebuildSolver",
        "an option that rebuilds the solver is set",
        lambda problem: problem.setOption("subSpaceSize", REBUILT_SUBSPACE_SIZE),
        isRebuildingSolver=True,
        # _createSolver assembles K, then K with the RBE artificial stiffness, to build the new preconditioner
        numSolverSetupAssemblies=2,
    ),
]
EVENTS_BY_NAME = {event.name: event for event in EVENTS}


def getProblemType(isNonlinear):
    """Return "nonlinear" or "linear", for docstrings and messages."""
    return "nonlinear" if isNonlinear else "linear"


def addEventTests(testClass, isNonlinear, makeTest):
    """Add a test_<event name> method to testClass for every event in EVENTS.

    makeTest(event, isNonlinear) returns the test function, with its docstring already set.
    """
    for event in EVENTS:
        testFunction = makeTest(event, isNonlinear)
        testFunction.__name__ = f"test_{event.name}"
        setattr(testClass, testFunction.__name__, testFunction)


def makeInvalidationTest(event, isNonlinear):
    """Make a test that the event marks K and the PC out of date exactly when the update rules say it should."""
    isMarkingStale = event.isMarkingJacobianStale(isNonlinear)
    expectedCount = int(isMarkingStale)
    # Only rebuilding the solver marks the PC out of date directly; otherwise the PC follows K's reassembly
    expectedPcOnlyCount = int(event.isRebuildingSolver)
    # A nonlinear solve with an external force runs Newton iterations, which may leave a lagged PC out of date
    isPcOnlyCountFlexible = isNonlinear and event.name == "solveWithFext"
    problemType = getProblemType(isNonlinear)

    def test(self):
        problem = makeUpToDateProblem(isNonlinear)
        event.apply(problem)
        with countExpensiveCalls(problem) as pcOnlyCounts:
            problem.updatePreconditioner()
        if not isPcOnlyCountFlexible:
            pcVerb = "should" if event.isRebuildingSolver else "should not"
            self.assertEqual(
                pcOnlyCounts.numFactorizations,
                expectedPcOnlyCount,
                f"{event.name} {pcVerb} mark the PC out of date on its own on a {problemType} problem, but "
                f"updatePreconditioner() alone made {pcOnlyCounts.numFactorizations} factorization(s)",
            )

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

    pcOutcome = (
        "refactors the PC" if event.isRebuildingSolver else "does not refactor the PC"
    )
    outcome = (
        "reassemble K and refactor the PC" if isMarkingStale else "recompute nothing"
    )
    test.__doc__ = (
        f"Given an up-to-date {problemType} problem,\n"
        f"when {event.description},\n"
        f"then updatePreconditioner() on its own {pcOutcome}, and the next updateJacobian() and "
        f"updatePreconditioner() {outcome}."
    )
    return test


class LinearInvalidationTest(unittest.TestCase):
    """Whether each event marks the Jacobian and preconditioner of a linear problem out of date."""

    N_PROCS = 1


class NonlinearInvalidationTest(unittest.TestCase):
    """Whether each event marks the Jacobian and preconditioner of a nonlinear problem out of date."""

    N_PROCS = 1


addEventTests(LinearInvalidationTest, False, makeInvalidationTest)
addEventTests(NonlinearInvalidationTest, True, makeInvalidationTest)


def assertAtLeastOrExactly(testCase, count, expectedCount, isAtLeast, message):
    """Assert count == expectedCount, or count >= expectedCount when isAtLeast."""
    if isAtLeast:
        testCase.assertGreaterEqual(count, expectedCount, message)
    else:
        testCase.assertEqual(count, expectedCount, message)


def isVariableWorkSolve(event, isNonlinear):
    """Whether the event is a nonlinear solve, whose number of Newton iterations (and so updates) is not predictable."""
    return isNonlinear and event.name in ("solve", "solveWithFext")


def makeJacobianUpdateTest(event, isNonlinear):
    """Make a test that the event reassembles an out-of-date K exactly when the update rules say it should."""
    expectedCount = int(event.isUpdatingJacobian) + event.numSolverSetupAssemblies
    isAtLeast = isVariableWorkSolve(event, isNonlinear)
    problemType = getProblemType(isNonlinear)
    if event.isUpdatingJacobian:
        outcome = "reassembles K"
    elif event.numSolverSetupAssemblies > 0:
        outcome = (
            f"assembles K exactly {event.numSolverSetupAssemblies} times while building the new solver, "
            "which does not count as bringing K up to date"
        )
    else:
        outcome = "does not reassemble K"

    def test(self):
        problem = makeUpToDateProblem(isNonlinear)
        EVENTS_BY_NAME["setDesignVars"].apply(problem)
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

    test.__doc__ = (
        f"Given a {problemType} problem whose K is out of date,\n"
        f"when {event.description},\n"
        f"then it {outcome}."
    )
    return test


def makePreconditionerUpdateTest(event, isNonlinear):
    """Make a test that the event refactors an out-of-date PC exactly when the update rules say it should."""
    expectedCount = int(event.isUpdatingPreconditioner)
    isAtLeast = isVariableWorkSolve(event, isNonlinear)
    problemType = getProblemType(isNonlinear)

    def test(self):
        problem = makeUpToDateProblem(isNonlinear)
        EVENTS_BY_NAME["setDesignVars"].apply(problem)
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

    outcome = (
        "refactors the PC"
        if event.isUpdatingPreconditioner
        else "does not refactor the PC"
    )
    test.__doc__ = (
        f"Given a {problemType} problem whose K is current but whose PC is out of date,\n"
        f"when {event.description},\n"
        f"then it {outcome}."
    )
    return test


class LinearJacobianUpdateTest(unittest.TestCase):
    """Whether each event reassembles the out-of-date Jacobian of a linear problem."""

    N_PROCS = 1


class NonlinearJacobianUpdateTest(unittest.TestCase):
    """Whether each event reassembles the out-of-date Jacobian of a nonlinear problem."""

    N_PROCS = 1


class LinearPreconditionerUpdateTest(unittest.TestCase):
    """Whether each event refactors the out-of-date preconditioner of a linear problem."""

    N_PROCS = 1


class NonlinearPreconditionerUpdateTest(unittest.TestCase):
    """Whether each event refactors the out-of-date preconditioner of a nonlinear problem."""

    N_PROCS = 1


addEventTests(LinearJacobianUpdateTest, False, makeJacobianUpdateTest)
addEventTests(NonlinearJacobianUpdateTest, True, makeJacobianUpdateTest)
addEventTests(LinearPreconditionerUpdateTest, False, makePreconditionerUpdateTest)
addEventTests(NonlinearPreconditionerUpdateTest, True, makePreconditionerUpdateTest)


class RepeatedSolveTest(unittest.TestCase):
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


class JacobianReuseMachine(RuleBasedStateMachine):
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
        # The Newton solver may skip its last PC update, so after a nonlinear solve the PC's state is not known
        self.isPcStateUnknown = False
        # A nonlinear solve with no load at all hits a separate ZeroDivisionError in NewtonSolver, so track whether
        # the problem has any load left
        self.isLoaded = True

    def applyEvent(self, event):
        """Apply the event, check its assemblies and factorizations against the model, then update the model."""
        isJacobianStale = len(self.jacobianStaleEvents) > 0
        isJacobianReassembled = event.isUpdatingJacobian and isJacobianStale
        isPcFactorExpected = event.isUpdatingPreconditioner and (
            len(self.pcStaleEvents) > 0 or isJacobianReassembled
        )
        expectedAssemblies = int(isJacobianReassembled) + event.numSolverSetupAssemblies
        expectedFactorizations = int(isPcFactorExpected)
        isFactorCountFlexible = (
            event.isUpdatingPreconditioner
            and self.isPcStateUnknown
            and not isPcFactorExpected
        )

        with countExpensiveCalls(self.problem) as counts:
            event.apply(self.problem)

        self.assertUpdatesMatchModel(
            event,
            counts,
            expectedAssemblies,
            expectedFactorizations,
            isFactorCountFlexible,
        )
        self.updateModel(event, isJacobianReassembled, isPcFactorExpected)

    def assertUpdatesMatchModel(
        self,
        event,
        counts,
        expectedAssemblies,
        expectedFactorizations,
        isFactorCountFlexible,
    ):
        """Assert the event's assemblies and factorizations match the model, with a message naming the cause."""
        isAtLeast = isVariableWorkSolve(event, self.isNonlinear)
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
        isPcMissOnlyFromJacobianMiss = (
            counts.numAssemblies < expectedAssemblies and len(self.pcStaleEvents) == 0
        )
        if (
            counts.numFactorizations < expectedFactorizations
            and not isPcMissOnlyFromJacobianMiss
        ):
            reasons = self.pcStaleEvents + (
                [f"K reassembled by {event.name}"] if expectedAssemblies > 0 else []
            )
            problems.append(
                f"{event.name} did not refactor the PC, but it should have been out of date because of: "
                f"{', '.join(reasons)}"
            )
        elif (
            counts.numFactorizations > expectedFactorizations
            and not isAtLeast
            and not (isFactorCountFlexible and counts.numFactorizations == 1)
        ):
            problems.append(
                f"{event.name} made {counts.numFactorizations} factorizations, expected {expectedFactorizations}; no "
                f"event since the PC was last factored should have marked it out of date: "
                f"{', '.join(self.eventsSincePcUpdate) or 'none'}"
            )
        assert len(problems) == 0, (
            f"{getProblemType(self.isNonlinear)} problem: " + "; ".join(problems)
        )

    def updateModel(self, event, isJacobianReassembled, isPcFactorExpected):
        """Update the model of what is out of date after the event."""
        isPcFactored = isPcFactorExpected or (
            event.isUpdatingPreconditioner and self.isPcStateUnknown
        )
        if isJacobianReassembled:
            self.jacobianStaleEvents = []
            self.eventsSinceJacobianUpdate = []
            if not event.isUpdatingPreconditioner:
                self.pcStaleEvents.append(f"K reassembled by {event.name}")
        else:
            self.eventsSinceJacobianUpdate.append(event.name)
        if isPcFactored:
            self.pcStaleEvents = []
            self.eventsSincePcUpdate = []
            self.isPcStateUnknown = False
        else:
            self.eventsSincePcUpdate.append(event.name)

        if event.isMarkingJacobianStale(self.isNonlinear):
            self.jacobianStaleEvents.append(event.name)
        if event.isRebuildingSolver:
            self.pcStaleEvents.append(event.name)
        if isVariableWorkSolve(event, self.isNonlinear):
            self.isPcStateUnknown = True
        if event.isAddingLoad:
            self.isLoaded = True
        if event.isRemovingLoads:
            self.isLoaded = False


def makeEventRule(event):
    """Make a state machine rule that applies the event."""

    def eventRule(self):
        self.applyEvent(event)

    eventRule.__name__ = event.name
    eventRule.__doc__ = f"Apply the {event.name} event: {event.description}."
    return eventRule


def isSolveAllowed(machine):
    """Whether the machine may run a plain solve, which on a nonlinear problem needs some load."""
    return not machine.isNonlinear or machine.isLoaded


for machineEvent in EVENTS:
    machineRule = rule()(makeEventRule(machineEvent))
    if machineEvent.name == "solve":
        machineRule = precondition(isSolveAllowed)(machineRule)
    setattr(JacobianReuseMachine, machineEvent.name, machineRule)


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
