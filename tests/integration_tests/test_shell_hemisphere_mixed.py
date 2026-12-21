import os

import numpy as np

from pytacs_analysis_base_test import PyTACSTestCase
from tacs import pytacs, elements, constitutive, functions

"""
Hemispherical shell constructed from mixed quad/tri shell elements.
The shell is subjected to an inward pressure and is supported at the rim.
The loads are applied in two equivilent load cases through the bdf:
    1. Using a PLOAD2 card
    2. Using a PLOAD4 card

A third load case, not specified in the bdf, is also added where the sturcture
is spun around its center at a constant angular velocity causing a centrifugal load.

tests StructuralMass, MomentOfInertia, KSFailure, KSDisplacement and Compliance functions and sensitivities
"""

base_dir = os.path.dirname(os.path.abspath(__file__))
bdf_file = os.path.join(base_dir, "./input_files/hemisphere.bdf")

omega = 2 * np.pi * np.array([0.0, 0.0, -10.0])
rotCenter = np.zeros(3)

ksweight = 10.0


class ProblemTest(PyTACSTestCase.PyTACSTest):
    N_PROCS = 2  # this is how many MPI processes to use for this TestCase.

    FUNC_REFS = {
        "PLOAD4_I_xx": 721.1211069280516,
        "PLOAD4_I_xy": 0.022821034524667785,
        "PLOAD4_I_xz": -0.13556886623133546,
        "PLOAD4_I_yy": 718.9187098539826,
        "PLOAD4_I_yz": 0.03770544659518303,
        "PLOAD4_I_zz": 1152.5803780307508,
        "PLOAD4_cg_x": 0.0009653731820888672,
        "PLOAD4_cg_y": -9.142270637656247e-05,
        "PLOAD4_cg_z": 0.49758219135768283,
        "PLOAD4_compliance": 280305620.91958255,
        "PLOAD4_ks_disp": 9.978916624572456,
        "PLOAD4_ks_vmfailure": 29.578427477101517,
        "PLOAD4_mass": 1737.3573166942433,
        "PLOAD2_I_xx": 721.1211069280516,
        "PLOAD2_I_xy": 0.022821034524667785,
        "PLOAD2_I_xz": -0.13556886623133546,
        "PLOAD2_I_yy": 718.9187098539826,
        "PLOAD2_I_yz": 0.03770544659518303,
        "PLOAD2_I_zz": 1152.5803780307508,
        "PLOAD2_cg_x": 0.0009653731820888672,
        "PLOAD2_cg_y": -9.142270637656247e-05,
        "PLOAD2_cg_z": 0.49758219135768283,
        "PLOAD2_compliance": 280305620.91958255,
        "PLOAD2_ks_disp": 9.978916624572456,
        "PLOAD2_ks_vmfailure": 29.578427477101517,
        "PLOAD2_mass": 1737.3573166942433,
        "Centrifugal_I_xx": 721.1211069280516,
        "Centrifugal_I_xy": 0.022821034524667785,
        "Centrifugal_I_xz": -0.13556886623133546,
        "Centrifugal_I_yy": 718.9187098539826,
        "Centrifugal_I_yz": 0.03770544659518303,
        "Centrifugal_I_zz": 1152.5803780307508,
        "Centrifugal_cg_x": 0.0009653731820888672,
        "Centrifugal_cg_y": -9.142270637656247e-05,
        "Centrifugal_cg_z": 0.49758219135768283,
        "Centrifugal_compliance": 311.0790160420035,
        "Centrifugal_ks_disp": 0.18584280434267725,
        "Centrifugal_ks_vmfailure": 0.2134693392134968,
        "Centrifugal_mass": 1737.3573166942433,
        "Centrifugal_firstOrder_I_xx": 721.1211069280516,
        "Centrifugal_firstOrder_I_xy": 0.022821034524667785,
        "Centrifugal_firstOrder_I_xz": -0.13556886623133546,
        "Centrifugal_firstOrder_I_yy": 718.9187098539826,
        "Centrifugal_firstOrder_I_yz": 0.03770544659518303,
        "Centrifugal_firstOrder_I_zz": 1152.5803780307508,
        "Centrifugal_firstOrder_cg_x": 0.0009653731820888672,
        "Centrifugal_firstOrder_cg_y": -9.142270637656247e-05,
        "Centrifugal_firstOrder_cg_z": 0.49758219135768283,
        "Centrifugal_firstOrder_compliance": 311.1321061723288,
        "Centrifugal_firstOrder_ks_disp": 0.1858430275742861,
        "Centrifugal_firstOrder_ks_vmfailure": 0.21347138768875454,
        "Centrifugal_firstOrder_mass": 1737.3573166942433,
    }

    def setup_tacs_problems(self, comm):
        """
        Setup pytacs object for problems we will be testing.
        """

        # Overwrite default check values
        if self.dtype == complex:
            self.rtol = 1e-8
            self.atol = 1e-8
            self.dh = 1e-50
        else:
            self.rtol = 2e-1
            self.atol = 1e-3
            self.dh = 1e-6

        # Instantiate FEA Assembler
        struct_options = {}

        def elem_call_back(
            dv_num, comp_id, comp_descript, elem_descripts, global_dvs, **kwargs
        ):
            # Material properties
            rho = 2780.0  # density kg/m^3
            E = 70e9  # Young's modulus (Pa)
            nu = 0.3  # Poisson's ratio
            ys = 270e6  # yield stress

            # Shell thickness
            t = 0.1  # m

            # Setup (isotropic) property and constitutive objects
            prop = constitutive.MaterialProperties(rho=rho, E=E, nu=nu, ys=ys)
            # Set one thickness dv for every component
            con = constitutive.IsoShellConstitutive(prop, t=t, tNum=dv_num)

            # For each element type in this component,
            # pass back the appropriate tacs element object
            elem_list = []
            transform = None
            for elem_descript in elem_descripts:
                if elem_descript in ["CQUAD4", "CQUADR"]:
                    elem = elements.Quad4Shell(transform, con)
                elif elem_descript in ["CTRIA3", "CTRIAR"]:
                    elem = elements.Tri3Shell(transform, con)
                else:
                    print("Uh oh, '%s' not recognized" % (elem_descript))
                elem_list.append(elem)

            # Add scale for thickness dv
            scale = [100.0]
            return elem_list, scale

        fea_assembler = pytacs.pyTACS(bdf_file, comm, options=struct_options)

        # Register rotational velocity and rotation center as global DVs
        omegaDV = fea_assembler.addGlobalDV("omega", omega)
        rotCenterDV = fea_assembler.addGlobalDV("rotCenter", rotCenter)

        # Set up constitutive objects and elements
        fea_assembler.initialize(elem_call_back)

        # Read in forces from BDF and create tacs struct problems
        tacs_probs = fea_assembler.createTACSProbsFromBDF()
        # Convert from dict to list
        tacs_probs = list(tacs_probs.values())

        # Create problem with centrifugal loads, both zeroth and first_order
        static_prob = fea_assembler.createStaticProblem("Centrifugal")
        static_prob.addCentrifugalLoad(
            omega,
            rotCenter,
            firstOrder=False,
            omegaDVNums=omegaDV,
            rotCenterDVNums=rotCenterDV,
        )
        tacs_probs.append(static_prob)

        static_prob = fea_assembler.createStaticProblem("Centrifugal_firstOrder")
        static_prob.addCentrifugalLoad(
            omega,
            rotCenter,
            firstOrder=True,
            omegaDVNums=omegaDV,
            rotCenterDVNums=rotCenterDV,
        )
        tacs_probs.append(static_prob)

        # Add Functions
        for problem in tacs_probs:
            problem.addFunction("mass", functions.StructuralMass)
            problem.addFunction("compliance", functions.Compliance)
            problem.addFunction(
                "ks_disp",
                functions.KSDisplacement,
                ksWeight=ksweight,
                direction=[-100.0, -100.0, -100.0],
            )
            problem.addFunction("ks_vmfailure", functions.KSFailure, ksWeight=ksweight)
            problem.addFunction(
                "cg_x", functions.CenterOfMass, direction=[1.0, 0.0, 0.0]
            )
            problem.addFunction(
                "cg_y", functions.CenterOfMass, direction=[0.0, 1.0, 0.0]
            )
            problem.addFunction(
                "cg_z", functions.CenterOfMass, direction=[0.0, 0.0, 1.0]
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
                direction1=[0.0, 0.0, 1.0],
                direction2=[0.0, 1.0, 0.0],
                aboutCM=True,
            )
            problem.addFunction(
                "I_zz",
                functions.MomentOfInertia,
                direction1=[0.0, 0.0, 1.0],
                direction2=[0.0, 0.0, 1.0],
                aboutCM=True,
            )

        return tacs_probs, fea_assembler

    def test_jacobian_scaling(self):
        """Test that the Jacobian contribution from the first order centrifugal load elements is scaled correctly by the
        loadScale parameter.

        We test that J(loadscale=1) - J(loadscale=0) = 2*(J(loadscale=0.5) - J(loadscale=0))
        """
        for prob in self.tacs_probs:
            if prob.name != "Centrifugal_firstOrder":
                continue

            prob.loadScale = 0.0
            prob.updateJacobian()
            mat = prob.getJacobian()
            kFull = np.copy(mat[0].toarray())

            prob.setLoadScale(1.0)
            prob.updateJacobian()
            mat = prob.getJacobian()
            kZero = np.copy(mat[0].toarray())

            prob.setLoadScale(0.5)
            prob.updateJacobian()
            mat = prob.getJacobian()
            kHalf = np.copy(mat[0].toarray())

            diff1 = kFull - kZero
            diff2 = kHalf - kZero

            self.assertNotEqual(np.real(np.linalg.norm(diff1)), 0.0)
            self.assertNotEqual(np.real(np.linalg.norm(diff2)), 0.0)

            np.testing.assert_allclose(diff1, 2 * diff2, atol=1e-3, rtol=1e-6)
