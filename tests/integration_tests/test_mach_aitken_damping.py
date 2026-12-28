"""
Test that the Aitken damping factor returned by StructProblem.solve is real.

The factor only sets the step size of the coupled iteration. In complex mode
an imaginary part would leak into the state and corrupt complex-step
derivatives, especially once the iteration has stalled at round-off.
"""

import os
import unittest

import numpy as np

from tacs import TACS, constitutive, elements, pyTACS
from tacs.mach import StructProblem

base_dir = os.path.dirname(os.path.abspath(__file__))
bdf_file = os.path.join(base_dir, "./input_files/coarse_beam.bdf")
load_file = os.path.join(base_dir, "./input_files/beam_load.dat")


def element_callback(dvNum, compID, compDescript, elemDescripts, specialDVs, **kwargs):
    """Create an isotropic aluminium shell element for the beam."""
    prop = constitutive.MaterialProperties(rho=2780.0, E=70.0e9, nu=0.0, ys=420.0e6)
    con = constitutive.IsoShellConstitutive(prop, t=0.01, tNum=0)
    transform = elements.ShellRefAxisTransform(np.array([1.0, 0.0, 0.0]))
    return elements.Quad4Shell(transform, con)


@unittest.skipUnless(
    TACS.dtype == complex,
    "The damping factor only has an imaginary part in complex mode",
)
class TestAitkenDamping(unittest.TestCase):
    N_PROCS = 1

    def setUp(self):
        FEAAssembler = pyTACS(bdf_file)
        FEAAssembler.initialize(element_callback)
        staticProb = FEAAssembler.createStaticProblem("tip_shear")
        self.structProb = StructProblem(staticProb, FEAAssembler, loadFile=load_file)

    def test_damping_is_real_in_complex_mode(self):
        """
        A complex-step perturbation of the loads leaves the Aitken factor real.
        """
        sp = self.structProb
        loads = sp.getExternalForce()
        sp.solve(damp=0.5, useAitkenAcceleration=True)

        # A load change that is not a uniform scaling gives the factor an imaginary part
        rng = np.random.default_rng(0)
        sp.setExternalForce(0.3 * loads + 1e-40j * rng.standard_normal(loads.shape))
        damp = sp.solve(damp=0.5, useAitkenAcceleration=True)

        self.assertEqual(np.imag(damp), 0.0)


if __name__ == "__main__":
    unittest.main()
