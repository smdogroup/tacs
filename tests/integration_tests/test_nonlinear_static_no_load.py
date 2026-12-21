"""
Test that a nonlinear StaticProblem with no loads at all can be solved.

With no load, the continuation solver's reference residual norm is zero, which the Newton solver's relative
convergence check used to divide by.
"""

import os
import unittest

import numpy as np
from mpi4py import MPI

from tacs import constitutive, elements, pytacs

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
BDF_FILE = os.path.join(BASE_DIR, "./input_files/debug_plate.bdf")


def elemCallBack(dvNum, compID, compDescript, elemDescripts, globalDVs, **kwargs):
    """Geometrically nonlinear isotropic aluminium shells."""
    prop = constitutive.MaterialProperties(rho=2800.0, E=70e9, nu=0.3, ys=400e6)
    con = constitutive.IsoShellConstitutive(prop, t=0.01, tNum=dvNum)
    transform = elements.ShellRefAxisTransform(np.array([0.0, 1.0, 0.0]))
    return elements.Quad4NonlinearShell(transform, con)


class UnloadedNonlinearSolveTest(unittest.TestCase):
    """Solving a nonlinear problem that has no loads."""

    def test_unloaded_solve(self):
        """
        Given a geometrically nonlinear static problem with no loads,
        when it is solved,
        then the solve converges without error and the displacements stay zero.
        """
        feaAssembler = pytacs.pyTACS(BDF_FILE, comm=MPI.COMM_WORLD)
        feaAssembler.initialize(elemCallBack)
        problem = feaAssembler.createStaticProblem("unloaded")

        hasConverged = problem.solve()

        self.assertTrue(hasConverged)
        np.testing.assert_array_equal(problem.getVariables(), 0.0)


if __name__ == "__main__":
    unittest.main()
