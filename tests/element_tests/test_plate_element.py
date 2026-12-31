import unittest

import numpy as np

from tacs import TACS, constitutive, elements


class ElementTest(unittest.TestCase):
    """
    Test the plate element models (TACSPlateModel and
    TACSThermoelasticPlateModel) through the 2D element class.

    The plate models do not yet implement the point-wise quantity
    derivatives (evalPointQuantitySens, addPointQuantityDVSens) or the
    adjoint-residual products (addWeakAdjProduct, evalWeakAdjXptSensProduct),
    so only the Jacobian is tested here.
    """

    def setUp(self):
        max_nodes = 64
        max_vars_per_nodes = 8
        max_vars = max_nodes * max_vars_per_nodes

        # fd/cs step size
        if TACS.dtype is complex:
            self.dh = 1e-200
            self.rtol = 1e-10
        else:
            self.dh = 1e-6
            self.rtol = 1e-2
        self.dtype = TACS.dtype

        self.atol = np.clip(1e-5 * self.rtol, 1e-14, 1e-8)
        self.print_level = 0

        # Set element index
        self.elem_index = 0
        # Set the simulation time
        self.time = 0.0

        # Set the variable arrays
        np.random.seed(30)  # Seed random numbers for deterministic/repeatable tests
        self.xpts = np.random.rand(3 * max_nodes).astype(self.dtype)
        np.random.seed(30)  # Seed random numbers for deterministic/repeatable tests
        self.vars = np.random.rand(max_vars).astype(self.dtype)
        self.dvars = self.vars.copy()
        self.ddvars = self.vars.copy()

        # Create the isotropic material. The thermal expansion coefficient is
        # deliberately large so that the thermal coupling terms in the
        # thermoelastic model are not negligible relative to the mechanical
        # terms.
        rho = 2700.0
        specific_heat = 921.096
        E = 70e3
        nu = 0.3
        ys = 270.0
        cte = 1.0e-2
        kappa = 230.0
        self.props = constitutive.MaterialProperties(
            rho=rho,
            specific_heat=specific_heat,
            E=E,
            nu=nu,
            ys=ys,
            alpha=cte,
            kappa=kappa,
        )

        # Create the basis functions for 2D
        self.bases = [
            elements.LinearTriangleBasis(),
            elements.QuadraticTriangleBasis(),
            elements.LinearQuadBasis(),
            elements.QuadraticQuadBasis(),
            elements.CubicQuadBasis(),
        ]

        # Create the shell stiffness used by the plate models
        con = constitutive.IsoShellConstitutive(self.props, t=1.0, tNum=0)

        # Set the model type
        self.models = [
            elements.PlateModel(con),
            elements.ThermoelasticPlateModel(con),
        ]

        # Seed random number generator in tacs for consistent test results
        elements.SeedRandomGenerator(0)

    def test_element_jacobian(self):
        for model in self.models:
            with self.subTest(model=model):
                for basis in self.bases:
                    with self.subTest(basis=basis):
                        element = elements.Element2D(model, basis)
                        fail = elements.TestElementJacobian(
                            element,
                            self.elem_index,
                            self.time,
                            self.xpts,
                            self.vars,
                            self.dvars,
                            self.ddvars,
                            -1,
                            self.dh,
                            self.print_level,
                            self.atol,
                            self.rtol,
                        )
                        self.assertFalse(fail)
