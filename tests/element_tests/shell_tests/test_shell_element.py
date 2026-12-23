import unittest

import numpy as np
from mpi4py import MPI
from scipy.spatial.transform import Rotation

from tacs import TACS, constitutive, elements


def generateTestFailMessage(element, transform, matType=None):
    message = f"Failed test with element {element.__class__.__name__}, transform {transform.__class__.__name__}"
    if matType is not None:
        if matType == TACS.STIFFNESS_MATRIX:
            matName = "stiffness"
        if matType == TACS.MASS_MATRIX:
            matName = "mass"
        if matType == TACS.GEOMETRIC_STIFFNESS_MATRIX:
            matName = "geometric stiffness"
        message += f", {matName} matrix"
    return message


def compute_strain_energy(element, xpts, state):
    """Return the strain energy of a single-element model with the given nodes and nodal state."""
    num_nodes = element.getNumNodes()
    creator = TACS.Creator(MPI.COMM_SELF, element.getVarsPerNode())
    creator.setGlobalConnectivity(
        num_nodes,
        np.array([0, num_nodes], dtype=np.intc),
        np.arange(num_nodes, dtype=np.intc),
        np.zeros(1, dtype=np.intc),
    )
    creator.setElements([element])
    creator.setNodes(xpts.ravel())
    assembler = creator.createTACS()
    state_vec = assembler.createVec()
    state_vec.getArray()[:] = state.ravel()
    assembler.setVariables(state_vec)
    return assembler.evalEnergies()[1]


def compute_matrix_product(element, xpts, state, direction, assemble):
    """Return the product of a single-element model's matrix, formed at the given state, with a direction."""
    num_nodes = element.getNumNodes()
    creator = TACS.Creator(MPI.COMM_SELF, element.getVarsPerNode())
    creator.setGlobalConnectivity(
        num_nodes,
        np.array([0, num_nodes], dtype=np.intc),
        np.arange(num_nodes, dtype=np.intc),
        np.zeros(1, dtype=np.intc),
    )
    creator.setElements([element])
    creator.setNodes(xpts)
    assembler = creator.createTACS()
    state_vec = assembler.createVec()
    direction_vec = assembler.createVec()
    product_vec = assembler.createVec()
    state_vec.getArray()[:] = state
    direction_vec.getArray()[:] = direction
    assembler.setVariables(state_vec)
    mat = assembler.createSchurMat()
    assemble(assembler, mat)
    mat.mult(direction_vec, product_vec)
    return product_vec.getArray().copy()


class ElementTest(unittest.TestCase):
    def setUp(self):
        max_nodes = 64
        max_vars_per_nodes = 8
        max_vars = max_nodes * max_vars_per_nodes

        # fd/cs step size
        if TACS.dtype is complex:
            self.dh = 1e-30
            self.rtol = 1e-10
        else:
            self.dh = 1e-6
            self.rtol = 1e-3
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
        self.vars = np.random.rand(max_vars).astype(self.dtype)
        self.dvars = np.random.rand(max_vars).astype(self.dtype)
        self.ddvars = np.random.rand(max_vars).astype(self.dtype)

        # Create the isotropic material
        rho = 2700.0
        specific_heat = 921.096
        E = 70e3
        nu = 0.3
        ys = 270.0
        cte = 24.0e-6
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

        ref_axis = np.array([0.0, 1.0, 1.0], dtype=self.dtype)
        self.transforms = [
            elements.ShellNaturalTransform(),
            elements.ShellRefAxisTransform(ref_axis),
        ]

        # TACS shell elements of various orders and types
        self.elements = [
            elements.Tri3Shell,
            elements.Quad4Shell,
            elements.Quad9Shell,
            elements.Quad16Shell,
            elements.Tri3ThermalShell,
            elements.Quad4ThermalShell,
            elements.Quad9ThermalShell,
            elements.Quad16ThermalShell,
            elements.Quad4NonlinearShell,
            elements.Quad9NonlinearShell,
            elements.Quad16NonlinearShell,
            elements.Tri3NonlinearShell,
            elements.Quad4NonlinearThermalShell,
            elements.Quad9NonlinearThermalShell,
            elements.Quad16NonlinearThermalShell,
            elements.Tri3NonlinearThermalShell,
            elements.Quad4NonlinearShellModRot,
            elements.Quad9NonlinearShellModRot,
            elements.Quad16NonlinearShellModRot,
            elements.Tri3NonlinearShellModRot,
            elements.Quad4ShellModRot,
            elements.Tri3ShellModRot,
        ]

        # The quaternion elements do not pass the residual test because of their Lagrange
        # multiplier constraint, and their Jacobian is not exact, so they are only used in
        # the sensitivity tests
        self.quaternion_elements = [
            elements.Quad4ShellQuaternion,
            elements.Tri3ShellQuaternion,
        ]

        # The thermal elements will not pass the residual test since they are not derived
        # from Lagrange's equations due to the presence of the thermal coupling equations.
        # They also fail the mat_sv_sens test, so we skip them there as well
        self.thermal_elements = [
            elements.Tri3ThermalShell,
            elements.Quad4ThermalShell,
            elements.Quad9ThermalShell,
            elements.Quad16ThermalShell,
            elements.Quad4NonlinearThermalShell,
            elements.Quad9NonlinearThermalShell,
            elements.Quad16NonlinearThermalShell,
            elements.Tri3NonlinearThermalShell,
        ]

        # Create stiffness, using an off-axis laminate with an offset so that the shear
        # coupling, membrane-bending coupling and first mass moment are all nonzero
        ply_props = constitutive.MaterialProperties(
            rho=rho,
            E1=54e3,
            E2=18e3,
            nu12=0.25,
            G12=9e3,
            G13=9e3,
            G23=9e3,
            Xt=2410.0,
            Xc=1040.0,
            Yt=73.0,
            Yc=173.0,
            S12=71.0,
        )
        ply = constitutive.OrthotropicPly(1.0, ply_props)
        self.con = constitutive.SmearedCompositeShellConstitutive(
            [ply, ply],
            1.0,
            np.deg2rad([0.0, 45.0]).astype(self.dtype),
            np.array([0.4, 0.6], dtype=self.dtype),
            thickness_dv_num=0,
            ply_fraction_dv_nums=np.array([1, 2], dtype=np.intc),
            t_offset=0.2,
        )

        # The laminate has no heat flux, so the thermal elements use an isotropic shell
        self.iso_con = constitutive.IsoShellConstitutive(self.props, t=1.0, tNum=0)

        # Set matrix types
        self.matrix_types = [
            TACS.STIFFNESS_MATRIX,
            TACS.MASS_MATRIX,
            TACS.GEOMETRIC_STIFFNESS_MATRIX,
        ]

        # Set quantity types
        self.quantity_types = [
            elements.FAILURE_INDEX,
            elements.STRAIN_ENERGY_DENSITY,
            elements.ELEMENT_DENSITY,
            elements.ELEMENT_DISPLACEMENT,
            elements.ELEMENT_DENSITY_MOMENT,
            elements.ELEMENT_MOMENT_OF_INERTIA,
            elements.ELEMENT_ENCLOSED_VOLUME,
        ]

        # Seed random number generator in tacs for consistent test results
        elements.SeedRandomGenerator(0)

    def make_element(self, element_handle, transform):
        """Create an element, giving the thermal elements the isotropic shell because the laminate has no heat flux."""
        con = self.iso_con if element_handle in self.thermal_elements else self.con
        return element_handle(transform, con)

    def test_element_residual(self):
        # Here we have to overwrite the step size rtol,
        # because TestElementResidual only supports FD testing right now
        dh = 1e-5
        rtol = 1e-2
        # Loop through every combination of transform type and shell element class and test residual
        for transform in self.transforms:
            with self.subTest(transform=transform):
                for element_handle in self.elements:
                    if element_handle not in self.thermal_elements:
                        with self.subTest(element=element_handle):
                            element = element_handle(transform, self.con)
                            fail = elements.TestElementResidual(
                                element,
                                self.elem_index,
                                self.time,
                                self.xpts,
                                self.vars,
                                self.dvars,
                                self.ddvars,
                                dh,
                                self.print_level,
                                self.atol,
                                rtol,
                            )
                            self.assertFalse(
                                fail,
                                msg=generateTestFailMessage(
                                    element=element, transform=transform
                                ),
                            )

    def test_element_jacobian(self):
        # Loop through every combination of transform type and shell element class and test Jacobian
        for transform in self.transforms:
            with self.subTest(transform=transform):
                for element_handle in self.elements:
                    with self.subTest(element=element_handle):
                        element = self.make_element(element_handle, transform)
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
                        self.assertFalse(
                            fail,
                            msg=generateTestFailMessage(
                                element=element, transform=transform
                            ),
                        )

    def test_adj_res_product(self):
        # Loop through every combination of transform type and shell element class and test adjoint residual-dvsens product
        for transform in self.transforms:
            with self.subTest(transform=transform):
                for element_handle in self.elements + self.quaternion_elements:
                    with self.subTest(element=element_handle):
                        element = self.make_element(element_handle, transform)
                        dvs = element.getDesignVars(self.elem_index)
                        fail = elements.TestAdjResProduct(
                            element,
                            self.elem_index,
                            self.time,
                            self.xpts,
                            self.vars,
                            self.dvars,
                            self.ddvars,
                            dvs,
                            self.dh,
                            self.print_level,
                            self.atol,
                            self.rtol,
                        )
                        self.assertFalse(
                            fail,
                            msg=generateTestFailMessage(
                                element=element, transform=transform
                            ),
                        )

    def test_adj_res_xpt_product(self):
        # Loop through every combination of transform type and shell element class and test adjoint residual-xptsens product
        for transform in self.transforms:
            with self.subTest(transform=transform):
                for element_handle in self.elements + self.quaternion_elements:
                    with self.subTest(element=element_handle):
                        element = self.make_element(element_handle, transform)
                        fail = elements.TestAdjResXptProduct(
                            element,
                            self.elem_index,
                            self.time,
                            self.xpts,
                            self.vars,
                            self.dvars,
                            self.ddvars,
                            self.dh,
                            self.print_level,
                            self.atol,
                            self.rtol,
                        )
                        self.assertFalse(
                            fail,
                            msg=generateTestFailMessage(
                                element=element, transform=transform
                            ),
                        )

    def test_element_mat_dv_sens(self):
        # Loop through every combination of transform type and shell element class and element matrix inner product sens
        for transform in self.transforms:
            with self.subTest(transform=transform):
                for element_handle in self.elements + self.quaternion_elements:
                    with self.subTest(element=element_handle):
                        element = self.make_element(element_handle, transform)
                        dvs = element.getDesignVars(self.elem_index)
                        for matrix_type in self.matrix_types:
                            with self.subTest(matrix_type=matrix_type):
                                fail = elements.TestElementMatDVSens(
                                    element,
                                    matrix_type,
                                    self.elem_index,
                                    self.time,
                                    self.xpts,
                                    self.vars,
                                    dvs,
                                    self.dh,
                                    self.print_level,
                                    self.atol,
                                    self.rtol,
                                )
                                self.assertFalse(
                                    fail,
                                    msg=generateTestFailMessage(
                                        element=element, transform=transform
                                    ),
                                )

    def test_element_mat_xpt_sens(self):
        # Loop through every combination of transform type and shell element class and element matrix inner product sens
        for transform in self.transforms:
            with self.subTest(transform=transform):
                for element_handle in self.elements + self.quaternion_elements:
                    with self.subTest(element=element_handle):
                        if element_handle not in self.thermal_elements:
                            element = element_handle(transform, self.con)
                            for matrix_type in self.matrix_types:
                                with self.subTest(matrix_type=matrix_type):
                                    fail = elements.TestElementMatXptSens(
                                        element,
                                        matrix_type,
                                        self.elem_index,
                                        self.time,
                                        self.xpts,
                                        self.vars,
                                        self.dh,
                                        self.print_level,
                                        self.atol,
                                        self.rtol,
                                    )
                                    self.assertFalse(
                                        fail,
                                        msg=generateTestFailMessage(
                                            element=element,
                                            transform=transform,
                                            matType=matrix_type,
                                        ),
                                    )

    def test_point_quantity_xpt_sens(self):
        # Loop through every combination of transform type and shell element class and
        # test the point quantity output node coordinate sensitivities
        for transform in self.transforms:
            with self.subTest(transform=transform):
                for element_handle in self.elements + self.quaternion_elements:
                    with self.subTest(element=element_handle):
                        if element_handle not in self.thermal_elements:
                            element = element_handle(transform, self.con)
                            for quantity_type in self.quantity_types:
                                with self.subTest(quantity_type=quantity_type):
                                    fail = elements.TestElementQuantityXptSens(
                                        element,
                                        self.elem_index,
                                        quantity_type,
                                        self.time,
                                        self.xpts,
                                        self.vars,
                                        self.dvars,
                                        self.ddvars,
                                        self.dh,
                                        self.print_level,
                                        self.atol,
                                        self.rtol,
                                    )
                                    self.assertFalse(
                                        fail,
                                        msg=generateTestFailMessage(
                                            element=element, transform=transform
                                        ),
                                    )

    def test_element_mat_sv_sens(self):
        # Loop through every combination of model and basis class and test element matrix inner product sens
        for transform in self.transforms:
            with self.subTest(transform=transform):
                for element_handle in self.elements + self.quaternion_elements:
                    with self.subTest(element=element_handle):
                        if element_handle not in self.thermal_elements:
                            element = element_handle(transform, self.con)
                            for matrix_type in self.matrix_types:
                                with self.subTest(matrix_type=matrix_type):
                                    fail = elements.TestElementMatSVSens(
                                        element,
                                        matrix_type,
                                        self.elem_index,
                                        self.time,
                                        self.xpts,
                                        self.vars,
                                        self.dh,
                                        self.print_level,
                                        self.atol,
                                        self.rtol,
                                    )
                                    self.assertFalse(
                                        fail,
                                        msg=generateTestFailMessage(
                                            element=element,
                                            transform=transform,
                                            matType=matrix_type,
                                        ),
                                    )

    def test_rotation_invariance(self):
        """
        Given each shell element and transform with an isotropic material,
        when the element's nodes and state variables are rigidly rotated,
        then its strain energy is unchanged.
        """
        rotation = Rotation.from_euler("xyz", [0.3, -0.7, 1.1]).as_matrix()
        for transform in self.transforms:
            with self.subTest(transform=transform):
                for element_handle in self.elements:
                    with self.subTest(element=element_handle):
                        element = element_handle(transform, self.iso_con)
                        num_nodes = element.getNumNodes()
                        vars_per_node = element.getVarsPerNode()
                        xpts = self.xpts[: 3 * num_nodes].reshape(-1, 3)
                        state = self.vars[: num_nodes * vars_per_node].reshape(
                            -1, vars_per_node
                        )
                        # Displacements and rotations are 3-vectors, temperature is a scalar
                        rotated_state = state.copy()
                        rotated_state[:, 0:3] = state[:, 0:3] @ rotation.T
                        rotated_state[:, 3:6] = state[:, 3:6] @ rotation.T

                        energy = compute_strain_energy(element, xpts, state)
                        rotated_energy = compute_strain_energy(
                            element, xpts @ rotation.T, rotated_state
                        )
                        np.testing.assert_allclose(
                            rotated_energy,
                            energy,
                            rtol=1e-10,
                            err_msg=generateTestFailMessage(element, transform),
                        )

    def test_geometric_stiffness(self):
        """
        Given a shell element and its nonlinear-strain equivalent,
        when the geometric stiffness matrix is formed about a displacement state,
        then it matches the derivative of the nonlinear tangent stiffness along that state.
        """
        step = 1e-3
        nonlinear_equivalents = {
            elements.Tri3Shell: elements.Tri3NonlinearShell,
            elements.Quad4Shell: elements.Quad4NonlinearShell,
            elements.Quad9Shell: elements.Quad9NonlinearShell,
            elements.Quad16Shell: elements.Quad16NonlinearShell,
            elements.Tri3NonlinearShell: elements.Tri3NonlinearShell,
            elements.Quad4NonlinearShell: elements.Quad4NonlinearShell,
            elements.Quad9NonlinearShell: elements.Quad9NonlinearShell,
            elements.Quad16NonlinearShell: elements.Quad16NonlinearShell,
        }

        def assemble_geometric(assembler, mat):
            assembler.assembleMatType(TACS.GEOMETRIC_STIFFNESS_MATRIX, mat)

        def assemble_tangent(assembler, mat):
            assembler.assembleJacobian(1.0, 0.0, 0.0, None, mat)

        for transform in self.transforms:
            for element_handle, nonlinear_handle in nonlinear_equivalents.items():
                with self.subTest(transform=transform, element=element_handle):
                    element = element_handle(transform, self.con)
                    nonlinear_element = nonlinear_handle(transform, self.con)
                    num_nodes = element.getNumNodes()
                    num_vars = element.getVarsPerNode() * num_nodes
                    xpts = self.xpts[: 3 * num_nodes]
                    state = self.vars[:num_vars]
                    direction = self.vars[num_vars : 2 * num_vars]

                    product = compute_matrix_product(
                        element, xpts, state, direction, assemble_geometric
                    )
                    forward, backward = (
                        compute_matrix_product(
                            nonlinear_element,
                            xpts,
                            sign * step * state,
                            direction,
                            assemble_tangent,
                        )
                        for sign in (1.0, -1.0)
                    )
                    reference = (forward - backward) / (2.0 * step)
                    np.testing.assert_allclose(
                        product,
                        reference,
                        rtol=0.0,
                        atol=1e-6 * np.linalg.norm(reference),
                        err_msg=generateTestFailMessage(element, transform),
                    )

    def test_nan_fails_verification(self):
        """Assert that the element Jacobian test reports a failure when the state variables contain a NaN."""
        element = elements.Quad4Shell(self.transforms[0], self.con)
        nan_vars = self.vars.copy()
        nan_vars[0] = np.nan
        fail = elements.TestElementJacobian(
            element,
            self.elem_index,
            self.time,
            self.xpts,
            nan_vars,
            self.dvars,
            self.ddvars,
            -1,
            self.dh,
            self.print_level,
            self.atol,
            self.rtol,
        )
        self.assertTrue(fail)


if __name__ == "__main__":
    unittest.main()
