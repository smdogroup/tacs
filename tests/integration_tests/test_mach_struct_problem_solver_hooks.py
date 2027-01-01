"""
Tests for the StructProblem methods that an external coupled solver uses to monitor and precondition the structure.
"""

import os
import unittest

import numpy as np

from tacs import TACS, constitutive, elements, pyTACS
from tacs.mach import StructProblem

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
BDF_FILE = os.path.join(BASE_DIR, "./input_files/plate.bdf")

DOF_PER_NODE = 6
Z_DISP_DOF = 2
SHELL_THICKNESS = 0.01
# Constrained entries are multiplied by large stiffness terms that then cancel, which limits the achievable accuracy
PRECON_REL_TOL = 1e-6


def makeStructProblem(isNonlinear: bool) -> StructProblem:
    """Create a StructProblem for a plate with a uniform out-of-plane force on every node."""
    shellClass = elements.Quad4NonlinearShell if isNonlinear else elements.Quad4Shell

    def elemCallBack(dvNum, compID, compDescript, elemDescripts, specialDVs, **kwargs):
        prop = constitutive.MaterialProperties(rho=2780.0, E=73.1e9, nu=0.33, ys=324e6)
        con = constitutive.IsoShellConstitutive(prop, t=SHELL_THICKNESS, tNum=-1)
        return shellClass(None, con)

    FEAAssembler = pyTACS(BDF_FILE)
    FEAAssembler.initialize(elemCallBack)
    structProb = StructProblem(FEAAssembler.createStaticProblem("plate"), FEAAssembler)

    force = np.zeros(structProb.getStates().size, dtype=TACS.dtype)
    force[Z_DISP_DOF::DOF_PER_NODE] = 1.0
    structProb.setExternalForce(force)
    return structProb


def computeGlobalNorm(structProb: StructProblem, localVec: np.ndarray) -> float:
    """Compute the 2-norm of a vector distributed over the problem's processes."""
    return np.sqrt(structProb.comm.allreduce(np.linalg.norm(localVec) ** 2))


class TestStructProblemSolverHooks(unittest.TestCase):
    N_PROCS = 2

    def test_start_norm(self):
        """
        Given a solved problem whose external force is then changed,
        when it is solved again,
        then the reported starting norm is that of the residual just before the second solve.
        """
        for isNonlinear in [False, True]:
            with self.subTest(isNonlinear=isNonlinear):
                structProb = makeStructProblem(isNonlinear)
                # Start the solve being tested from a nonzero state, otherwise the starting and initial norms are equal
                structProb.solve()
                structProb.setExternalForce(2.0 * structProb.getExternalForce())
                expectedNorm = computeGlobalNorm(structProb, structProb.getResidual())

                structProb.solve()

                initNorm, startNorm, _ = structProb.getResNorms()
                np.testing.assert_allclose(startNorm, expectedNorm, rtol=1e-10)
                self.assertFalse(np.isclose(startNorm, initNorm))

    def test_forward_precon(self):
        """
        Given an up-to-date factorization of the stiffness matrix,
        when the NK or direct preconditioner is applied to a random vector that is nonzero on the constrained rows,
        then multiplying the result by the stiffness matrix recovers the vector.
        """
        for isNonlinear in [False, True]:
            structProb = makeStructProblem(isNonlinear)
            structProb.solve()
            structProb.staticProblem.updateJacobian()
            structProb.staticProblem.updatePreconditioner()

            rng = np.random.default_rng(structProb.comm.rank)
            vec = rng.standard_normal(structProb.getStates().size).astype(TACS.dtype)

            for preconName in ["globalNKPreCon", "globalDirectPreCon"]:
                with self.subTest(isNonlinear=isNonlinear, precon=preconName):
                    preconditioned = getattr(structProb, preconName)(vec)
                    error = structProb.getdSduVec(preconditioned) - vec
                    self.assertLess(
                        computeGlobalNorm(structProb, error),
                        PRECON_REL_TOL * computeGlobalNorm(structProb, vec),
                    )


if __name__ == "__main__":
    unittest.main()
