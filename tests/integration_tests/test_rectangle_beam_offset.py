import os
import unittest

import numpy as np

from pytacs_analysis_base_test import PyTACSTestCase
from tacs import pytacs, elements, constitutive, functions, TACS

"""
This is the same test cases as `test_rectangle_beam_tractions.py`, but the beam element is offset
in the y and z directions, so that the beam axis no longer aligns with the nodes of the model.
This test ensures that the beam solution is invariant under trivial transformation:

6 noded beam model 1 meter long in x' direction.
The cross-section is a solid rectangle with the following properties:
    w = 0.1
    t = 0.05
We apply a distributed gravity load and a centrifugal load.
We test KSDisplacement, KSFailure, StructuralMass, CenterOfMass, MomentOfInertia, and Compliance
functions and sensitivities.
"""

TACS_IS_COMPLEX = TACS.dtype == complex

base_dir = os.path.dirname(os.path.abspath(__file__))
bdf_file = os.path.join(base_dir, "./input_files/beam_model.bdf")

ksweight = 10.0


class ProblemTest(PyTACSTestCase.PyTACSTest):
    N_PROCS = 2  # this is how many MPI processes to use for this TestCase.

    FUNC_REFS = {
        "centrifugal_I_xx": 2.3592239273284576e-16,
        "centrifugal_I_xy": 0.0,
        "centrifugal_I_xz": 0.0,
        "centrifugal_I_yy": 1.1362500000000009,
        "centrifugal_I_yz": 0.0,
        "centrifugal_I_zz": 1.127812500000001,
        "centrifugal_cgx": 0.49999999999999994,
        "centrifugal_cgy": 0.024999999999999998,
        "centrifugal_cgz": -0.049999999999999996,
        "centrifugal_compliance": 14686.800599144588,
        "centrifugal_ks_vmfailure": 438.9292876934843,
        "centrifugal_mass": 13.500000000000004,
        "centrifugal_x_disp": -9.365796213644959,
        "centrifugal_y_disp": 44.27846726551686,
        "centrifugal_z_disp": -17.148805403003838,
        "gravity_I_xx": 2.3592239273284576e-16,
        "gravity_I_xy": 0.0,
        "gravity_I_xz": 0.0,
        "gravity_I_yy": 1.1362500000000009,
        "gravity_I_yz": 0.0,
        "gravity_I_zz": 1.127812500000001,
        "gravity_cgx": 0.49999999999999994,
        "gravity_cgy": 0.024999999999999998,
        "gravity_cgz": -0.049999999999999996,
        "gravity_compliance": 2746.4492783179626,
        "gravity_ks_vmfailure": 254.217933438948,
        "gravity_mass": 13.500000000000004,
        "gravity_x_disp": -2.5386505819178455,
        "gravity_y_disp": 966.3471866667168,
        "gravity_z_disp": 144.24112601679934,
    }

    def setup_tacs_problems(self, comm):
        """
        Setup pytacs object for problems we will be testing.
        """

        # Overwrite default check values
        if self.dtype == complex:
            self.rtol = 1e-6
            self.atol = 1e-6
            self.dh = 1e-50
        else:
            self.rtol = 2e-1
            self.atol = 1e-3
            self.dh = 1e-6

        # Material properties
        rho = 2700.0  # density kg/m^3
        E = 70.0e3  # Young's modulus (Pa)
        nu = 0.3  # Poisson's ratio
        ys = 2.7e3  # yield stress

        # Beam dimensions
        t = 0.05  # m
        w = 0.1  # m

        # Callback function used to setup TACS element objects and DVs
        def elem_call_back(
            dv_num, comp_id, comp_descript, elem_descripts, global_dvs, **kwargs
        ):
            # Setup (isotropic) property and constitutive objects
            prop = constitutive.MaterialProperties(rho=rho, E=E, nu=nu, ys=ys)
            con = constitutive.IsoRectangleBeamConstitutive(
                prop,
                t=t,
                tNum=dv_num,
                w=w,
                wNum=dv_num + 1,
                tOffset=0.5,
                wOffset=-0.5,
            )
            refAxis = np.array([0.0, 1.0, 0.0])
            transform = elements.BeamRefAxisTransform(refAxis)
            # pass back the appropriate tacs element object
            elem = elements.Beam2(transform, con)
            return elem

        # Instantiate FEA Assembler
        struct_options = {}

        fea_assembler = pytacs.pyTACS(bdf_file, comm, options=struct_options)

        # Register rotational velocity and rotation center as global DVs
        omegaDV = fea_assembler.addGlobalDV("omega", [10.0, 3.0, 5.0])
        rotCenterDV = fea_assembler.addGlobalDV("rotCenter", [0.5, -0.025, 0.05])

        # Set up constitutive objects and elements
        fea_assembler.initialize(elem_call_back)

        grav_prob = fea_assembler.createStaticProblem("gravity")
        grav_prob.addInertialLoad([-10.0, 3.0, 5.0])

        rot_prob = fea_assembler.createStaticProblem("centrifugal")
        rot_prob.addCentrifugalLoad(
            [10.0, 3.0, 5.0],
            [0.5, -0.025, 0.05],
            omegaDVNums=omegaDV,
            rotCenterDVNums=rotCenterDV,
        )

        probs = [grav_prob, rot_prob]

        # Set convergence to be tight for test
        for problem in probs:
            problem.setOption("L2Convergence", 1e-15)
            problem.setOption("L2ConvergenceRel", 1e-15)

        # Add Functions
        for problem in probs:
            problem.addFunction("mass", functions.StructuralMass)
            problem.addFunction("compliance", functions.Compliance)
            problem.addFunction("ks_vmfailure", functions.KSFailure, ksWeight=ksweight)
            problem.addFunction(
                "x_disp",
                functions.KSDisplacement,
                ksWeight=ksweight,
                direction=[10.0, 0.0, 0.0],
            )
            problem.addFunction(
                "y_disp",
                functions.KSDisplacement,
                ksWeight=ksweight,
                direction=[0.0, 10.0, 0.0],
            )
            problem.addFunction(
                "z_disp",
                functions.KSDisplacement,
                ksWeight=ksweight,
                direction=[0.0, 0.0, 10.0],
            )
            problem.addFunction(
                "cgx", functions.CenterOfMass, direction=[1.0, 0.0, 0.0]
            )
            problem.addFunction(
                "cgy", functions.CenterOfMass, direction=[0.0, 1.0, 0.0]
            )
            problem.addFunction(
                "cgz", functions.CenterOfMass, direction=[0.0, 0.0, 1.0]
            )
            problem.addFunction(
                "I_xx",
                functions.MomentOfInertia,
                direction1=[1.0, 0.0, 0.0],
                direction2=[1.0, 0.0, 0.0],
                aboutCM=True,
            )
            problem.addFunction(
                "I_xy",
                functions.MomentOfInertia,
                direction1=[1.0, 0.0, 0.0],
                direction2=[0.0, 1.0, 0.0],
                aboutCM=True,
            )
            problem.addFunction(
                "I_xz",
                functions.MomentOfInertia,
                direction1=[1.0, 0.0, 0.0],
                direction2=[0.0, 0.0, 1.0],
                aboutCM=True,
            )
            problem.addFunction(
                "I_yy",
                functions.MomentOfInertia,
                direction1=[0.0, 1.0, 0.0],
                direction2=[0.0, 1.0, 0.0],
                aboutCM=True,
            )
            problem.addFunction(
                "I_yz",
                functions.MomentOfInertia,
                direction1=[0.0, 1.0, 0.0],
                direction2=[0.0, 0.0, 1.0],
                aboutCM=True,
            )
            problem.addFunction(
                "I_zz",
                functions.MomentOfInertia,
                direction1=[0.0, 0.0, 1.0],
                direction2=[0.0, 0.0, 1.0],
                aboutCM=True,
            )

        return probs, fea_assembler

    # We have to skip these tests in complex mode because the beam
    # element uses complex step to approximate the Jacobian and this
    # leads to issues with complex stepping the sensitivities.
    @unittest.skipIf(TACS_IS_COMPLEX, "Skipping test_total_dv_sensitivities")
    def test_total_dv_sensitivities(self):
        super().test_total_dv_sensitivities()

    @unittest.skipIf(TACS_IS_COMPLEX, "Skipping test_total_xpt_sensitivities")
    def test_total_xpt_sensitivities(self):
        super().test_total_xpt_sensitivities()
