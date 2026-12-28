"""
Tests of how pyTACS classifies models as linear or nonlinear, and of the problem types that depend on it.
"""

import os
import unittest

from tacs import constitutive, elements, pyTACS
from tacs.utilities import Error

base_dir = os.path.dirname(os.path.abspath(__file__))
# This plate has nonzero prescribed displacements
bdf_file = os.path.join(base_dir, "./input_files/plate_shear_buckle.bdf")


def make_fea_assembler(shell_class):
    """Create a pyTACS object for the plate using the given shell element class."""

    def elem_call_back(
        dv_num, comp_id, comp_descript, elem_descripts, global_dvs, **kwargs
    ):
        prop = constitutive.MaterialProperties(rho=2500.0, E=70e9, nu=0.3, ys=464e6)
        con = constitutive.IsoShellConstitutive(prop, t=0.05, tNum=dv_num)
        return shell_class(None, con)

    fea_assembler = pyTACS(bdf_file, options={"printTiming": False})
    fea_assembler.initialize(elem_call_back)
    return fea_assembler


class NonlinearityCheckTest(unittest.TestCase):
    N_PROCS = 2

    def test_prescribed_displacements(self):
        """Assert that a linear model with nonzero prescribed displacements is not classified as nonlinear."""
        self.assertFalse(make_fea_assembler(elements.Quad4Shell).isNonlinear)

    def test_nonlinear_buckling_raises(self):
        """Assert that creating a buckling problem for a model with nonlinear elements raises a TACS Error."""
        fea_assembler = make_fea_assembler(elements.Quad4NonlinearShell)
        with self.assertRaises(Error):
            fea_assembler.createBucklingProblem("buckling", 10.0, 1)


if __name__ == "__main__":
    unittest.main()
