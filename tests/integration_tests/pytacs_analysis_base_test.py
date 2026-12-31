import glob
import os
import tempfile
import unittest

import numpy as np
from mpi4py import MPI

from tacs import elements
from tacs import TACS
from tacs import problems
from tacs import constraints

"""
This is a base class for running pytacs unit test cases.
This base class will test function evaluations, total
sensitivities, and f5 file writing for the user-specified problems
implemented by the child test case. When the user creates a new test
based on this class only one method, setup_tacs_problems, is required
to be defined in the child class. See the virtual method
implementation for this method below for more details.

NOTE: The child class must NOT implement its own setUp method
for the unittest class. This is handled in the base class.
"""


class PyTACSTestCase:
    class PyTACSTest(unittest.TestCase):
        dtype = TACS.dtype

        N_PROCS = 1  # this is how many MPI processes to use for this TestCase.

        FUNC_REFS = {}

        def setUp(self):
            # Default fd/cs step size and tolerances
            # Can be overridden in child class
            if self.dtype == complex:
                self.rtol = 1e-11
                self.atol = 1e-8
                self.dh = 1e-50
            else:
                self.rtol = 1e-2
                self.atol = 1e-4
                self.dh = 1e-5

            # Set the MPI communicator
            if not hasattr(self, "comm"):
                self.comm = MPI.COMM_WORLD

            self.absolute_compare = False

            self.skip_equilibrium_check = False

            # Setup tacs problems to be tested
            self.tacs_probs, self.fea_assembler = self.setup_tacs_problems(self.comm)

            # Get the design variable values
            self.dv0 = self.fea_assembler.getOrigDesignVars()
            # Initial nodal location vector
            self.xpts0 = self.fea_assembler.getOrigNodes()
            # Create temporary dv vec for doing fd/cs
            self.dv1 = np.zeros_like(self.dv0, dtype=self.dtype)
            self.dv_pert = np.zeros_like(self.dv0, dtype=self.dtype)
            self.xpts1 = np.zeros_like(self.xpts0, dtype=self.dtype)
            self.xpts_pert = np.zeros_like(self.xpts0, dtype=self.dtype)

            # Populate fd/cs perturbation vectors based on user-defined method
            self.setup_tacs_vecs(self.fea_assembler, self.dv_pert, self.xpts_pert)

            # Seed random number generator in tacs for consistent test results
            elements.SeedRandomGenerator(0)

        def setup_tacs_problems(self, comm):
            """
            Setup pytacs object and problems we will be testing.
            Must be defined in child class that inherits from this class.
            This method should return a list of problems to be tested,
            and the corresponding pytacs assembler used to create these problems.
            """
            raise NotImplementedError(
                "Child class must implement a 'setup_tacs_problems' method"
            )
            return

        def setup_tacs_vecs(self, fea_assembler, dv_pert_vec, xpts_pert_vec):
            """
            Setup user-defined vectors for analysis and fd/cs sensitivity verification
            """
            # Create temporary dv vec for doing fd/cs
            dv_pert_vec[:] = 1.0

            # Define perturbation array that moves all nodes on shell
            xpts = fea_assembler.getOrigNodes()
            xpts_pert_vec[:] = xpts

            return

        def test_solve(self):
            """
            Test linear solve and function evaluations
            """
            # solve
            funcs = self.run_solve()

            # Test functions values against historical values
            for prob in self.tacs_probs:
                with self.subTest(problem=prob.name):
                    if isinstance(prob, problems.TACSProblem):
                        func_list = prob.getFunctionKeys()
                    elif isinstance(prob, constraints.TACSConstraint):
                        func_list = prob.getConstraintKeys()
                    for func_name in func_list:
                        with self.subTest(function=func_name):
                            func_key = prob.name + "_" + func_name
                            if func_key in self.FUNC_REFS:
                                # Convert to abs value if requested
                                if self.absolute_compare:
                                    funcs[func_key] = abs(funcs[func_key])
                                    self.FUNC_REFS[func_key] = abs(
                                        self.FUNC_REFS[func_key]
                                    )
                                # Test values
                                np.testing.assert_allclose(
                                    funcs[func_key],
                                    self.FUNC_REFS[func_key],
                                    rtol=self.rtol,
                                    atol=self.atol,
                                )

        def test_equilibrium(self):
            """
            Test that the applied and reaction forces and moments are in equilibrium for the solved state.
            """

            if self.skip_equilibrium_check:
                self.skipTest("Skipping equilibrium check as requested.")

            for prob in self.tacs_probs:
                with self.subTest(problem=prob.name):
                    if isinstance(prob, problems.StaticProblem):
                        prob.solve()

                        # Get the node coordinates
                        nodes = self.fea_assembler.localToGlobalArray(
                            prob.getNodes()
                        ).reshape(-1, 3)

                        # Get reaction forces and moments
                        reactionsVec = self.fea_assembler.createVec(asBVec=True)

                        self.fea_assembler.assembler.computeReactions(
                            prob.res, reactionsVec
                        )

                        reactions = self.fea_assembler.localToGlobalArray(
                            reactionsVec.getArray()
                        ).reshape(-1, self.fea_assembler.varsPerNode)

                        # Get applied forces and moments on non-constrained DOFs
                        appliedVec = self.fea_assembler.createVec(asBVec=True)
                        prob.setLoadScale(0.0)
                        prob.getResidual(appliedVec)
                        self.fea_assembler.assembler.applyBCs(appliedVec)

                        applied = self.fea_assembler.localToGlobalArray(
                            appliedVec.getArray()
                        ).reshape(-1, self.fea_assembler.varsPerNode)

                        # Sum applied and reaction forces and moments
                        totalReaction = np.sum(reactions, axis=0)
                        totalApplied = np.sum(applied, axis=0)
                        if reactions.shape[1] == 6:
                            totalReaction[3:] += np.sum(
                                np.cross(nodes, reactions[:, :3]), axis=0
                            )
                            totalApplied[3:] += np.sum(
                                np.cross(nodes, applied[:, :3]), axis=0
                            )

                        np.testing.assert_allclose(
                            np.real(totalReaction),
                            np.real(-totalApplied),
                            rtol=self.rtol,
                            atol=self.atol,
                            err_msg=f"Equilibrium check failed for problem {prob.name}, total reaction {totalReaction}, total applied {totalApplied}",
                        )

        def test_total_dv_sensitivities(self):
            """
            Test total dv sensitivity through adjoint against fd/cs
            """
            # Skip this check if no dvs were added to model
            num_dvs = self.fea_assembler.getTotalNumDesignVars()
            if num_dvs == 0:
                return

            # Initial solve
            funcs = self.run_solve()

            # Compute the total derivative w.r.t. material design variables using adjoint
            func_sens = self.run_sensitivities(includeDVSens=True)

            # Compute the total derivative w.r.t. material design variables using fd/cs
            self.dv1 = self.perturb_tacs_vec(self.dv0, self.dv_pert)
            # Run perturbed solution
            funcs_pert = self.run_solve(dv=self.dv1)

            # Tests cs/fd against sensitivity from adjoint
            for prob in self.tacs_probs:
                with self.subTest(problem=prob.name):
                    if isinstance(prob, problems.TACSProblem):
                        func_list = prob.getFunctionKeys()
                    elif isinstance(prob, constraints.TACSConstraint):
                        func_list = prob.getConstraintKeys()
                    for func_name in func_list:
                        with self.subTest(function=func_name):
                            func_key = prob.name + "_" + func_name
                            if func_key in self.FUNC_REFS:
                                # project exact sens
                                dfddv_proj = func_sens[func_key]["struct"].dot(
                                    self.dv_pert
                                )
                                # Get contribution across all procs
                                dfddv_proj = self.comm.allreduce(dfddv_proj, op=MPI.SUM)
                                # Compute approximate sens
                                fdv_sens_approx = self.compute_fdcs_approx(
                                    funcs_pert[func_key], funcs[func_key]
                                )
                                # Convert to abs value if requested
                                if self.absolute_compare:
                                    dfddv_proj = np.abs(dfddv_proj)
                                    fdv_sens_approx = np.abs(fdv_sens_approx)
                                # Test values
                                np.testing.assert_allclose(
                                    dfddv_proj,
                                    fdv_sens_approx,
                                    rtol=self.rtol,
                                    atol=self.atol,
                                )

        def test_static_adjoint_consistency(self):
            """
            Test that the solution returned by solveAdjoint actually satisfies K^T phi = rhs
            """
            # Initial solve
            self.run_solve()
            for prob in self.tacs_probs:
                if isinstance(prob, problems.StaticProblem):
                    with self.subTest(problem=prob.name):
                        mask = self.fea_assembler.createVec()
                        mask[:] = 1.0
                        self.fea_assembler.applyBCsToVec(mask)
                        bc_rows = mask == 0.0
                        n = prob.getVariables().size
                        rhs = np.random.default_rng(0).standard_normal(n)

                        phi = np.zeros(n)
                        prob.solveAdjoint(rhs, phi)
                        # Compute K^T phi
                        product = np.zeros(n)
                        prob.addJacVecProduct(phi, product, transpose=True)
                        np.testing.assert_allclose(
                            product[~bc_rows],
                            rhs[~bc_rows],
                            rtol=self.rtol,
                            atol=self.atol,
                        )
                        np.testing.assert_allclose(
                            product[bc_rows],
                            rhs[bc_rows],
                            rtol=self.rtol,
                            atol=self.atol,
                        )

        def test_total_xpt_sensitivities(self):
            """
            Test total xpt sensitivity through adjoint against fd/cs
            """
            # Initial solve
            funcs = self.run_solve()

            # Compute the total derivative w.r.t. material design variables using adjoint
            func_sens = self.run_sensitivities(includeXptSens=True)

            # Compute the total derivative w.r.t. nodal xpt locations using fd/cs
            self.xpts1 = self.perturb_tacs_vec(self.xpts0, self.xpts_pert)
            # Run perturbed solution
            funcs_pert = self.run_solve(xpts=self.xpts1)

            # Tests cs/fd against sensitivity from adjoint
            for prob in self.tacs_probs:
                with self.subTest(problem=prob.name):
                    if isinstance(prob, problems.TACSProblem):
                        func_list = prob.getFunctionKeys()
                    elif isinstance(prob, constraints.TACSConstraint):
                        func_list = prob.getConstraintKeys()
                    for func_name in func_list:
                        with self.subTest(function=func_name):
                            func_key = prob.name + "_" + func_name
                            if func_key in self.FUNC_REFS:
                                # project exact sens
                                dfdx_proj = func_sens[func_key]["Xpts"].dot(
                                    self.xpts_pert
                                )
                                # Get contribution across all procs
                                dfdx_proj = self.comm.allreduce(dfdx_proj, op=MPI.SUM)
                                # Compute approximate sens
                                f_xpt_sens_approx = self.compute_fdcs_approx(
                                    funcs_pert[func_key], funcs[func_key]
                                )
                                # Convert to abs value if requested
                                if self.absolute_compare:
                                    dfdx_proj = np.abs(dfdx_proj)
                                    f_xpt_sens_approx = np.abs(f_xpt_sens_approx)
                                # Test values
                                np.testing.assert_allclose(
                                    dfdx_proj,
                                    f_xpt_sens_approx,
                                    rtol=self.rtol,
                                    atol=self.atol,
                                )

        def test_write_solution(self):
            """
            Test f5 solution writing procedure, and that the file written last for
            each problem reads back as the state of the assembler
            """
            # Create temporary directory to write f5 file to (only on root)
            tmp_dir = None
            tmp_dir_name = None
            if self.comm.rank == 0:
                tmp_dir = tempfile.TemporaryDirectory()
                tmp_dir_name = tmp_dir.name
            # Broadcast temp directory name to other procs
            tmp_dir_name = self.comm.bcast(tmp_dir_name, root=0)

            # Loop through each problem
            for prob in self.tacs_probs:
                if isinstance(prob, problems.TACSProblem):
                    # Solve problem
                    prob.solve()
                    # Write solution
                    prob.writeSolution(outputDir=tmp_dir_name)
                    # The assembler still holds the last time step or mode written
                    with self.subTest(problem=prob.name):
                        self.check_last_f5_file(
                            os.path.join(tmp_dir_name, f"{prob.name}_000*.f5")
                        )

                if isinstance(prob, problems.StaticProblem):
                    prob.writeSolutionHistory(outputDir=tmp_dir_name)

            if self.comm.rank == 0:
                # Loop through each problem and make sure solution file exists and history file exists if static nonlinear problem
                for prob in self.tacs_probs:
                    if isinstance(prob, problems.TACSProblem):
                        with self.subTest(problem=prob.name):
                            base_name = os.path.join(tmp_dir_name, f"{prob.name}_000")
                            if isinstance(prob, problems.StaticProblem):
                                f5_file = f"{base_name}.f5"
                                self.assertTrue(
                                    os.path.exists(f5_file), msg=f"{f5_file} not found"
                                )
                                history_file = f"{base_name}.pkl"
                                if prob.isNonlinear:
                                    self.assertTrue(
                                        os.path.exists(history_file),
                                        msg=f"{history_file} not found",
                                    )
                                else:
                                    self.assertFalse(
                                        os.path.exists(history_file),
                                        msg=f"{history_file} found but should not have been",
                                    )
                            else:
                                if isinstance(prob, problems.TransientProblem):
                                    num_steps = prob.getNumTimeSteps() + 1
                                else:  # ModalProblem or BucklingProblem
                                    num_steps = prob.getNumEigs()
                                for i in range(num_steps):
                                    f5_file = f"{base_name}_%3.3d.f5" % (i)
                                    self.assertTrue(
                                        os.path.exists(f5_file), msg=f"{f5_file} exists"
                                    )

                # delete all files in temp dir
                tmp_dir.cleanup()

        def check_last_f5_file(self, pattern):
            """
            Check that the last f5 file matching a pattern holds the component,
            nodes and variables of every element in the assembler
            """
            assembler = self.fea_assembler.assembler
            local_elems = []
            for ii, elem in enumerate(assembler.getElements()):
                _, xpts, states, _, _ = assembler.getElementData(ii)
                local_elems.append(
                    (
                        elem.getComponentNum(),
                        xpts.real.reshape(-1, 3),
                        states.real.reshape(-1, assembler.getVarsPerNode()),
                    )
                )
            # The file lists the elements of each proc in turn
            gathered = self.comm.gather(local_elems, root=0)
            if self.comm.rank != 0:
                return
            elem_comps, elem_xpts, elem_states = zip(
                *(elem for proc_elems in gathered for elem in proc_elems), strict=True
            )

            loader = TACS.FH5Loader()
            loader.loadData(sorted(glob.glob(pattern))[-1])

            comp_names = self.fea_assembler.fam
            self.assertEqual(
                [loader.getComponentName(ii) for ii in range(len(comp_names))],
                list(comp_names),
            )

            comps, _, ptr, conn = loader.getConnectivity()
            np.testing.assert_array_equal(comps, elem_comps)
            np.testing.assert_array_equal(np.diff(ptr), [len(x) for x in elem_xpts])

            # The file stores single precision
            _, node_data = loader.getContinuousData()
            expected = np.hstack(
                [np.concatenate(elem_xpts), np.concatenate(elem_states)]
            )
            np.testing.assert_allclose(
                node_data[conn, : expected.shape[1]], expected, rtol=1e-6, atol=1e-30
            )

        def run_solve(self, dv=None, xpts=None):
            """
            Run a linear solve at specified design point and return functions of interest
            """
            if dv is None:
                dv = self.dv0

            if xpts is None:
                xpts = self.xpts0

            # Solve each problem and evaluate functions
            funcs = {}
            for prob in self.tacs_probs:
                # Set the design variables
                prob.setDesignVars(dv)
                # Set node locations
                prob.setNodes(xpts)
                if isinstance(prob, problems.TACSProblem):
                    # Solve problem
                    prob.solve()
                    # Evaluate functions
                    prob.evalFunctions(funcs)
                elif isinstance(prob, constraints.TACSConstraint):
                    # Evaluate functions
                    prob.evalConstraints(funcs)

            return funcs

        def run_sensitivities(
            self, dv=None, xpts=None, includeDVSens=False, includeXptSens=False
        ):
            """
            Run a sensitivity solve at specified design point and return sens of  functions of interest
            """
            if dv is None:
                dv = self.dv0

            if xpts is None:
                xpts = self.xpts0

            # Solve each problem and evaluate function sens
            funcs_sens = {}
            funcs = {}
            for prob in self.tacs_probs:
                # Set the design variables
                prob.setDesignVars(dv)
                # Set node locations
                prob.setNodes(xpts)
                if isinstance(prob, problems.TACSProblem):
                    # Solve problem
                    prob.solve()
                    # Evaluate functions
                    prob.evalFunctions(funcs)
                    prob.evalFunctionsSens(
                        funcs_sens,
                        includeDVSens=includeDVSens,
                        includeXptSens=includeXptSens,
                    )
                elif isinstance(prob, constraints.TACSConstraint):
                    # Evaluate functions
                    prob.evalConstraints(funcs)
                    prob.evalConstraintsSens(
                        funcs_sens,
                        includeDVSens=includeDVSens,
                        includeXptSens=includeXptSens,
                    )

            return funcs_sens

        def perturb_tacs_vec(self, vec_in, vec_pert):
            """
            Perform fd/cs perturbation on tacs vector as follows
            vec_out = vec_in + scale * vec_pert

            where:
                scale = dh * 1j, in complex mode
                scale = dh, in real mode
            """
            if self.dtype == complex:
                vec_out = vec_in + self.dh * 1j * vec_pert
            else:
                vec_out = vec_in + self.dh * vec_pert
            return vec_out

        def compute_fdcs_approx(self, vec1, vec0):
            """
            Perform fd/cs calculation to approximate sensitivities

            difference performed as follows:
                sens = imag(vec1) / dh, in complex mode
                sens = (vec1 - vec0) / dh, in real mode
            """
            if self.dtype == complex:
                sens_approx = np.imag(vec1) / self.dh
            else:
                sens_approx = (vec1 - vec0) / self.dh
            return sens_approx
