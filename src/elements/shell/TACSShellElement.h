#ifndef TACS_SHELL_ELEMENT_H
#define TACS_SHELL_ELEMENT_H

#include "TACSDirector.h"
#include "TACSElement.h"
#include "TACSElementAlgebra.h"
#include "TACSElementTypes.h"
#include "TACSElementVerification.h"
#include "TACSShellCentrifugalForce.h"
#include "TACSShellConstitutive.h"
#include "TACSShellElementModel.h"
#include "TACSShellElementTransform.h"
#include "TACSShellInertialForce.h"
#include "TACSShellInplaneElementModel.h"
#include "TACSShellPressure.h"
#include "TACSShellTraction.h"
#include "TACSShellUtilities.h"

/*
  The nonlinear strain model that goes with each strain model. The geometric
  stiffness matrix is the derivative of the nonlinear tangent stiffness along
  the state, so its inner-product sensitivities are formed from the residual
  of the element with the nonlinear strains.
*/
template <class model>
struct TacsShellNonlinearStrain {
  typedef model type;
};
template <>
struct TacsShellNonlinearStrain<TACSShellLinearModel> {
  typedef TACSShellNonlinearModel type;
};
template <>
struct TacsShellNonlinearStrain<TACSShellInplaneLinearModel> {
  typedef TACSShellInplaneNonlinearModel type;
};

template <class quadrature, class basis, class director, class model>
class TACSShellElement : public TACSElement {
 public:
  // Offset within the solution vector to the rotational
  // parametrization defined via the director class. Here the offset
  // is 3 corresponding to the (u, v, w) displacements of the
  // mid-surface of the shell.
  static const int offset = 3;

  // The number of variables defined at each node of the shell
  // element.  There are 3 mid-surface displacements plus however many
  // parameters are defined by the director class for the
  // parametrization.
  static const int vars_per_node = offset + director::NUM_PARAMETERS;

  // The number of nodes for this element. This is derived from the
  // basis function class. This is just a handy re-definition since
  // this constant is used in many locations within the element.
  static const int num_nodes = basis::NUM_NODES;

  TACSShellElement(TACSShellTransform *_transform,
                   TACSShellConstitutive *_con) {
    transform = _transform;
    transform->incref();

    con = _con;
    con->incref();
  }

  ~TACSShellElement() {
    if (transform) {
      transform->decref();
    }

    if (con) {
      con->decref();
    }
  }

  const char *getObjectName() { return "TACSShellElement"; }

  int getVarsPerNode() { return vars_per_node; }
  int getNumNodes() { return num_nodes; }

  ElementLayout getLayoutType() { return basis::getLayoutType(); }

  ElementType getElementType() { return TACS_BEAM_OR_SHELL_ELEMENT; }

  int getNumQuadraturePoints() { return quadrature::getNumQuadraturePoints(); }

  double getQuadratureWeight(int n) {
    return quadrature::getQuadratureWeight(n);
  }

  double getQuadraturePoint(int n, double pt[]) {
    return quadrature::getQuadraturePoint(n, pt);
  }

  int getNumElementFaces() { return quadrature::getNumElementFaces(); }

  int getNumFaceQuadraturePoints(int face) {
    return quadrature::getNumFaceQuadraturePoints(face);
  }

  double getFaceQuadraturePoint(int face, int n, double pt[],
                                double tangent[]) {
    return quadrature::getFaceQuadraturePoint(face, n, pt, tangent);
  }

  int getDesignVarNums(int elemIndex, int dvLen, int dvNums[]) {
    return con->getDesignVarNums(elemIndex, dvLen, dvNums);
  }

  int setDesignVars(int elemIndex, int dvLen, const TacsScalar dvs[]) {
    return con->setDesignVars(elemIndex, dvLen, dvs);
  }

  int getDesignVars(int elemIndex, int dvLen, TacsScalar dvs[]) {
    return con->getDesignVars(elemIndex, dvLen, dvs);
  }

  int getDesignVarRange(int elemIndex, int dvLen, TacsScalar lb[],
                        TacsScalar ub[]) {
    return con->getDesignVarRange(elemIndex, dvLen, lb, ub);
  }

  int getNumTractionComponents() { return 3; }

  TACSElement *createElementTraction(int faceIndex, const TacsScalar t[],
                                     const int *tracDVNums = NULL) {
    return new TACSShellTraction<vars_per_node, quadrature, basis>(t, 1,
                                                                   tracDVNums);
  }

  TACSElement *createElementPressure(int faceIndex, TacsScalar p,
                                     int pressureDVNum = -1) {
    return new TACSShellPressure<vars_per_node, quadrature, basis>(
        p, pressureDVNum);
  }

  TACSElement *createElementInertialForce(const TacsScalar accelVec[],
                                          const int *accelVecDVNums = NULL) {
    return new TACSShellInertialForce<vars_per_node, quadrature, basis>(
        con, accelVec, accelVecDVNums);
  }

  TACSElement *createElementCentrifugalForce(
      const TacsScalar omega[], const TacsScalar rotCenter[],
      const bool first_order = false, const int *omegaDVNums = NULL,
      const int *rotCenterDVNums = NULL) {
    return new TACSShellCentrifugalForce<vars_per_node, quadrature, basis>(
        con, omega, rotCenter, first_order, omegaDVNums, rotCenterDVNums);
  }

  void computeEnergies(int elemIndex, double time, const TacsScalar Xpts[],
                       const TacsScalar vars[], const TacsScalar dvars[],
                       TacsScalar *Te, TacsScalar *Pe);

  void addResidual(int elemIndex, double time, const TacsScalar *Xpts,
                   const TacsScalar *vars, const TacsScalar *dvars,
                   const TacsScalar *ddvars, TacsScalar *res);

  void addJacobian(int elemIndex, double time, TacsScalar alpha,
                   TacsScalar beta, TacsScalar gamma, const TacsScalar Xpts[],
                   const TacsScalar vars[], const TacsScalar dvars[],
                   const TacsScalar ddvars[], TacsScalar res[],
                   TacsScalar mat[]);

  void getMatType(ElementMatrixType matType, int elemIndex, double time,
                  const TacsScalar Xpts[], const TacsScalar vars[],
                  TacsScalar mat[]);

  void addAdjResProduct(int elemIndex, double time, TacsScalar scale,
                        const TacsScalar psi[], const TacsScalar Xpts[],
                        const TacsScalar vars[], const TacsScalar dvars[],
                        const TacsScalar ddvars[], int dvLen,
                        TacsScalar dfdx[]);

  void addAdjResXptProduct(int elemIndex, double time, TacsScalar scale,
                           const TacsScalar psi[], const TacsScalar Xpts[],
                           const TacsScalar vars[], const TacsScalar dvars[],
                           const TacsScalar ddvars[], TacsScalar fXptSens[]);

  void addPointQuantityXptSens(int elemIndex, int quantityType, double time,
                               TacsScalar scale, int n, double pt[],
                               const TacsScalar Xpts[], const TacsScalar vars[],
                               const TacsScalar dvars[],
                               const TacsScalar ddvars[],
                               const TacsScalar dfddetXd,
                               const TacsScalar dfdq[], TacsScalar dfdXpts[]);

  int evalPointQuantity(int elemIndex, int quantityType, double time, int n,
                        double pt[], const TacsScalar Xpts[],
                        const TacsScalar vars[], const TacsScalar dvars[],
                        const TacsScalar ddvars[], TacsScalar *detXd,
                        TacsScalar *quantity);

  void addPointQuantityDVSens(int elemIndex, int quantityType, double time,
                              TacsScalar scale, int n, double pt[],
                              const TacsScalar Xpts[], const TacsScalar vars[],
                              const TacsScalar dvars[],
                              const TacsScalar ddvars[],
                              const TacsScalar dfdq[], int dvLen,
                              TacsScalar dfdx[]);

  void addPointQuantitySVSens(int elemIndex, int quantityType, double time,
                              TacsScalar alpha, TacsScalar beta,
                              TacsScalar gamma, int n, double pt[],
                              const TacsScalar Xpts[], const TacsScalar vars[],
                              const TacsScalar dvars[],
                              const TacsScalar ddvars[],
                              const TacsScalar dfdq[], TacsScalar dfdu[]);

  void addMatDVSensInnerProduct(ElementMatrixType matType, int elemIndex,
                                double time, TacsScalar scale,
                                const TacsScalar psi[], const TacsScalar phi[],
                                const TacsScalar Xpts[],
                                const TacsScalar vars[], int dvLen,
                                TacsScalar dfdx[]);

  void addMatXptSensInnerProduct(ElementMatrixType matType, int elemIndex,
                                 double time, TacsScalar scale,
                                 const TacsScalar psi[], const TacsScalar phi[],
                                 const TacsScalar Xpts[],
                                 const TacsScalar vars[], TacsScalar dfdXpts[]);

  void getMatSVSensInnerProduct(ElementMatrixType matType, int elemIndex,
                                double time, const TacsScalar psi[],
                                const TacsScalar phi[], const TacsScalar Xpts[],
                                const TacsScalar vars[], TacsScalar dfdu[]);

  void getOutputData(int elemIndex, ElementType etype, int write_flag,
                     const TacsScalar Xpts[], const TacsScalar vars[],
                     const TacsScalar dvars[], const TacsScalar ddvars[],
                     int ld_data, TacsScalar *data);

  void getAverageStresses(int elemIndex, ElementType etype,
                          const TacsScalar Xpts[], const TacsScalar vars[],
                          const TacsScalar dvars[], const TacsScalar ddvars[],
                          TacsScalar *avgStresses);

 private:
  // Set sizes for the different components
  static const int usize = 3 * num_nodes;
  static const int dsize = 3 * num_nodes;
  static const int csize = 9 * num_nodes;
  static const int num_vars = vars_per_node * num_nodes;

  // The element with the strains that the geometric stiffness is based on
  typedef TACSShellElement<quadrature, basis, director,
                           typename TacsShellNonlinearStrain<model>::type>
      NonlinearElement;

  // Are the strains linear in the state variables?
  static bool hasLinearStrain() {
    return typeid(model) == typeid(TACSShellLinearModel) ||
           typeid(model) == typeid(TACSShellInplaneLinearModel);
  }

  static double getMaxAbs(const TacsScalar q[]);
  static int getMatProductTerms(ElementMatrixType matType,
                                const TacsScalar vars[], const TacsScalar phi[],
                                double coef[], double a[], double b[]);

  TACSShellTransform *transform;
  TACSShellConstitutive *con;
};

/*
  Compute the kinetic and potential energies of the shell
*/
template <class quadrature, class basis, class director, class model>
void TACSShellElement<quadrature, basis, director, model>::computeEnergies(
    int elemIndex, double time, const TacsScalar *Xpts, const TacsScalar *vars,
    const TacsScalar *dvars, TacsScalar *Te, TacsScalar *Ue) {
  // Zero the kinetic and potential energies
  TacsScalar Telem = 0.0;
  TacsScalar Uelem = 0.0;

  // Compute the number of quadrature points
  const int nquad = quadrature::getNumQuadraturePoints();

  // Compute the node normal directions
  TacsScalar fn[3 * num_nodes], Xdn[9 * num_nodes];
  TacsShellComputeNodeNormals<basis>(Xpts, fn, Xdn);

  // Store information about the transformation and derivatives at each node for
  // the drilling degrees of freedom
  TacsScalar etn[num_nodes];
  TacsScalar XdinvTn[9 * num_nodes], Tn[9 * num_nodes];
  TacsScalar u0xn[9 * num_nodes], Ctn[csize];
  TacsShellComputeDrillStrain<vars_per_node, offset, basis, director, model>(
      transform, Xdn, fn, vars, XdinvTn, Tn, u0xn, Ctn, etn);

  // Compute the director rates
  TacsScalar d[dsize], ddot[dsize];
  director::template computeDirectorRates<vars_per_node, offset, num_nodes>(
      vars, dvars, fn, d, ddot);

  // Set the total number of tying points needed for this element
  TacsScalar ety[basis::NUM_TYING_POINTS];
  model::template computeTyingStrain<vars_per_node, basis>(Xpts, fn, vars, d,
                                                           ety);

  // Loop over each quadrature point and add the residual contribution
  for (int quad_index = 0; quad_index < nquad; quad_index++) {
    // Get the quadrature weight
    double pt[3];
    double weight = quadrature::getQuadraturePoint(quad_index, pt);

    // Compute X, X,xi and the interpolated normal n0
    TacsScalar X[3], Xxi[6], n0[3], T[9], et;
    basis::template interpFields<3, 3>(pt, Xpts, X);
    basis::template interpFieldsGrad<3, 3>(pt, Xpts, Xxi);
    basis::template interpFields<3, 3>(pt, fn, n0);
    basis::template interpFields<1, 1>(pt, etn, &et);

    // Compute the transformation at the quadrature point
    transform->computeTransform(Xxi, n0, T);

    // Evaluate the displacement gradient at the point
    TacsScalar XdinvT[9], XdinvzT[9];
    TacsScalar u0x[9], u1x[9];
    TacsScalar detXd = TacsShellComputeDispGrad<vars_per_node, basis>(
        pt, Xpts, vars, fn, d, Xxi, n0, T, XdinvT, XdinvzT, u0x, u1x);
    detXd *= weight;

    // Evaluate the tying components of the strain
    TacsScalar gty[6];  // The symmetric components of the tying strain
    basis::interpTyingStrain(pt, ety, gty);

    // Compute the symmetric parts of the tying strain
    TacsScalar e0ty[6];  // e0ty = XdinvT^{T}*gty*XdinvT
    mat3x3SymmTransformTranspose(XdinvT, gty, e0ty);

    // Compute the set of strain components
    TacsScalar e[9];  // The components of the strain
    model::evalStrain(u0x, u1x, e0ty, e);
    e[8] = et;

    // Compute the corresponding stresses
    TacsScalar s[9];
    con->evalStress(elemIndex, pt, X, e, s);

    Uelem +=
        0.5 * detXd *
        (s[0] * e[0] + s[1] * e[1] + s[2] * e[2] + s[3] * e[3] + s[4] * e[4] +
         s[5] * e[5] + s[6] * e[6] + s[7] * e[7] + s[8] * e[8]);

    // Evaluate the mass moments
    TacsScalar moments[3];
    con->evalMassMoments(elemIndex, pt, X, moments);

    // Compute the velocities and the director velocities
    TacsScalar u0dot[3], d0dot[3];
    basis::template interpFields<vars_per_node, 3>(pt, dvars, u0dot);
    basis::template interpFields<3, 3>(pt, ddot, d0dot);

    Telem += 0.5 * detXd *
             (moments[0] * vec3Dot(u0dot, u0dot) +
              2.0 * moments[1] * vec3Dot(u0dot, d0dot) +
              moments[2] * vec3Dot(d0dot, d0dot));
  }

  *Te = Telem;
  *Ue = Uelem;
}

/*
  Add the residual to the provided vector
*/
template <class quadrature, class basis, class director, class model>
void TACSShellElement<quadrature, basis, director, model>::addResidual(
    int elemIndex, double time, const TacsScalar Xpts[],
    const TacsScalar vars[], const TacsScalar dvars[],
    const TacsScalar ddvars[], TacsScalar res[]) {
  // Compute the number of quadrature points
  const int nquad = quadrature::getNumQuadraturePoints();

  // Derivative of the director field and matrix at each point
  TacsScalar dd[dsize];
  memset(dd, 0, 3 * num_nodes * sizeof(TacsScalar));

  // Compute the node normal directions
  TacsScalar fn[3 * num_nodes], Xdn[9 * num_nodes];
  TacsShellComputeNodeNormals<basis>(Xpts, fn, Xdn);

  // Compute the drill strain penalty at each node
  TacsScalar etn[num_nodes], detn[num_nodes];
  memset(detn, 0, num_nodes * sizeof(TacsScalar));

  // Store information about the transformation and derivatives at each node for
  // the drilling degrees of freedom
  TacsScalar XdinvTn[9 * num_nodes], Tn[9 * num_nodes];
  TacsScalar u0xn[9 * num_nodes], Ctn[csize];
  TacsShellComputeDrillStrain<vars_per_node, offset, basis, director, model>(
      transform, Xdn, fn, vars, XdinvTn, Tn, u0xn, Ctn, etn);

  TacsScalar d[dsize], ddot[dsize], dddot[dsize];
  director::template computeDirectorRates<vars_per_node, offset, num_nodes>(
      vars, dvars, ddvars, fn, d, ddot, dddot);

  // Compute the tying strain values
  TacsScalar ety[basis::NUM_TYING_POINTS], dety[basis::NUM_TYING_POINTS];
  memset(dety, 0, basis::NUM_TYING_POINTS * sizeof(TacsScalar));
  model::template computeTyingStrain<vars_per_node, basis>(Xpts, fn, vars, d,
                                                           ety);

  // Loop over each quadrature point and add the residual contribution
  for (int quad_index = 0; quad_index < nquad; quad_index++) {
    // Get the quadrature weight
    double pt[3];
    double weight = quadrature::getQuadraturePoint(quad_index, pt);

    // Compute X, X,xi and the interpolated normal n0
    TacsScalar X[3], Xxi[6], n0[3], T[9], et;
    basis::template interpFields<3, 3>(pt, Xpts, X);
    basis::template interpFieldsGrad<3, 3>(pt, Xpts, Xxi);
    basis::template interpFields<3, 3>(pt, fn, n0);
    basis::template interpFields<1, 1>(pt, etn, &et);

    // Compute the transformation at the quadrature point
    transform->computeTransform(Xxi, n0, T);

    // Evaluate the displacement gradient at the point
    TacsScalar XdinvT[9], XdinvzT[9];
    TacsScalar u0x[9], u1x[9];
    TacsScalar detXd = TacsShellComputeDispGrad<vars_per_node, basis>(
        pt, Xpts, vars, fn, d, Xxi, n0, T, XdinvT, XdinvzT, u0x, u1x);
    detXd *= weight;

    // Evaluate the tying components of the strain
    TacsScalar gty[6];  // The symmetric components of the tying strain
    basis::interpTyingStrain(pt, ety, gty);

    // Compute the symmetric parts of the tying strain
    TacsScalar e0ty[6];  // e0ty = XdinvT^{T}*gty*XdinvT
    mat3x3SymmTransformTranspose(XdinvT, gty, e0ty);

    // Compute the set of strain components
    TacsScalar e[9];  // The components of the strain
    model::evalStrain(u0x, u1x, e0ty, e);
    e[8] = et;

    // Compute the corresponding stresses
    TacsScalar s[9];
    con->evalStress(elemIndex, pt, X, e, s);

    // Compute the derivative of the product of the stress and strain
    // with respect to u0x, u1x and e0ty
    TacsScalar du0x[9], du1x[9], de0ty[6];
    model::evalStrainSens(detXd, s, u0x, u1x, du0x, du1x, de0ty);

    // Add the contribution to the drilling strain
    TacsScalar det = detXd * s[8];
    basis::template addInterpFieldsTranspose<1, 1>(pt, &det, detn);

    // Add the contributions to the residual from du0x, du1x and dCt
    TacsShellAddDispGradSens<vars_per_node, basis>(pt, T, XdinvT, XdinvzT, du0x,
                                                   du1x, res, dd);

    // Compute the of the tying strain w.r.t. derivative w.r.t. the coefficients
    TacsScalar dgty[6];
    mat3x3SymmTransformTransSens(XdinvT, de0ty, dgty);

    // Evaluate the tying strain
    basis::addInterpTyingStrainTranspose(pt, dgty, dety);

    // Evaluate the mass moments
    TacsScalar moments[3];
    con->evalMassMoments(elemIndex, pt, X, moments);

    // Evaluate the second time derivatives
    TacsScalar u0ddot[3], d0ddot[3];
    basis::template interpFields<vars_per_node, 3>(pt, ddvars, u0ddot);
    basis::template interpFields<3, 3>(pt, dddot, d0ddot);

    // Add the contributions to the derivative
    TacsScalar du0dot[3];
    du0dot[0] = detXd * (moments[0] * u0ddot[0] + moments[1] * d0ddot[0]);
    du0dot[1] = detXd * (moments[0] * u0ddot[1] + moments[1] * d0ddot[1]);
    du0dot[2] = detXd * (moments[0] * u0ddot[2] + moments[1] * d0ddot[2]);
    basis::template addInterpFieldsTranspose<vars_per_node, 3>(pt, du0dot, res);

    TacsScalar dd0dot[3];
    dd0dot[0] = detXd * (moments[1] * u0ddot[0] + moments[2] * d0ddot[0]);
    dd0dot[1] = detXd * (moments[1] * u0ddot[1] + moments[2] * d0ddot[1]);
    dd0dot[2] = detXd * (moments[1] * u0ddot[2] + moments[2] * d0ddot[2]);
    basis::template addInterpFieldsTranspose<3, 3>(pt, dd0dot, dd);
  }

  // Add the contribution to the residual from the drill strain
  TacsShellAddDrillStrainSens<vars_per_node, offset, basis, director, model>(
      Xdn, fn, vars, XdinvTn, Tn, u0xn, Ctn, detn, res);

  // Add the contributions from the tying strain
  model::template addComputeTyingStrainTranspose<vars_per_node, basis>(
      Xpts, fn, vars, d, dety, res, dd);

  // Add the contributions to the director field
  director::template addDirectorResidual<vars_per_node, offset, num_nodes>(
      vars, dvars, ddvars, fn, dd, res);

  // Add the contribution from the rotation constraint (defined by the
  // rotational parametrization) - if any
  director::template addRotationConstraint<vars_per_node, offset, num_nodes>(
      vars, res);
}

/*
  Add the contributions to the residual and Jacobian matrix
*/
template <class quadrature, class basis, class director, class model>
void TACSShellElement<quadrature, basis, director, model>::addJacobian(
    int elemIndex, double time, TacsScalar alpha, TacsScalar beta,
    TacsScalar gamma, const TacsScalar Xpts[], const TacsScalar vars[],
    const TacsScalar dvars[], const TacsScalar ddvars[], TacsScalar res[],
    TacsScalar mat[]) {
  // Compute the number of quadrature points
  const int nquad = quadrature::getNumQuadraturePoints();

  // Derivative of the director field
  TacsScalar dd[dsize];
  memset(dd, 0, dsize * sizeof(TacsScalar));

  // Second derivatives required for the director
  TacsScalar d2d[dsize * dsize], d2du[usize * dsize];
  TacsScalar d2Tdotd[dsize * dsize], d2Tdotu[usize * dsize];
  memset(d2d, 0, sizeof(TacsScalar) * dsize * dsize);
  memset(d2du, 0, sizeof(TacsScalar) * usize * dsize);
  memset(d2Tdotd, 0, sizeof(TacsScalar) * dsize * dsize);
  memset(d2Tdotu, 0, sizeof(TacsScalar) * usize * dsize);

  // Zero the contributions to the tying strain derivatives
  TacsScalar dety[basis::NUM_TYING_POINTS];
  TacsScalar d2ety[basis::NUM_TYING_POINTS * basis::NUM_TYING_POINTS];
  TacsScalar d2etyu[basis::NUM_TYING_POINTS * usize];
  TacsScalar d2etyd[basis::NUM_TYING_POINTS * dsize];
  memset(dety, 0, basis::NUM_TYING_POINTS * sizeof(TacsScalar));
  memset(
      d2ety, 0,
      basis::NUM_TYING_POINTS * basis::NUM_TYING_POINTS * sizeof(TacsScalar));
  memset(d2etyu, 0, basis::NUM_TYING_POINTS * usize * sizeof(TacsScalar));
  memset(d2etyd, 0, basis::NUM_TYING_POINTS * dsize * sizeof(TacsScalar));

  // Compute the node normal directions
  TacsScalar fn[3 * num_nodes], Xdn[9 * num_nodes];
  TacsShellComputeNodeNormals<basis>(Xpts, fn, Xdn);

  // Compute the drill strain penalty at each node
  TacsScalar etn[num_nodes], detn[num_nodes];
  TacsScalar d2etn[num_nodes * num_nodes];
  memset(detn, 0, num_nodes * sizeof(TacsScalar));
  memset(d2etn, 0, sizeof(TacsScalar) * num_nodes * num_nodes);

  // Store information about the transformation and derivatives at each node for
  // the drilling degrees of freedom
  TacsScalar XdinvTn[9 * num_nodes], Tn[9 * num_nodes];
  TacsScalar u0xn[9 * num_nodes], Ctn[csize];
  TacsShellComputeDrillStrain<vars_per_node, offset, basis, director, model>(
      transform, Xdn, fn, vars, XdinvTn, Tn, u0xn, Ctn, etn);

  TacsScalar d[dsize], ddot[dsize], dddot[dsize];
  director::template computeDirectorRates<vars_per_node, offset, num_nodes>(
      vars, dvars, ddvars, fn, d, ddot, dddot);

  // Set the total number of tying points needed for this element
  TacsScalar ety[basis::NUM_TYING_POINTS];
  model::template computeTyingStrain<vars_per_node, basis>(Xpts, fn, vars, d,
                                                           ety);

  // Loop over each quadrature point and add the residual contribution
  for (int quad_index = 0; quad_index < nquad; quad_index++) {
    // Get the quadrature weight
    double pt[3];
    double weight = quadrature::getQuadraturePoint(quad_index, pt);

    // Compute X, X,xi and the interpolated normal n0
    TacsScalar X[3], Xxi[6], n0[3], T[9], et;
    basis::template interpFields<3, 3>(pt, Xpts, X);
    basis::template interpFieldsGrad<3, 3>(pt, Xpts, Xxi);
    basis::template interpFields<3, 3>(pt, fn, n0);
    basis::template interpFields<1, 1>(pt, etn, &et);

    // Compute the transformation at the quadrature point
    transform->computeTransform(Xxi, n0, T);

    // Evaluate the displacement gradient at the point
    TacsScalar XdinvT[9], XdinvzT[9];
    TacsScalar u0x[9], u1x[9];
    TacsScalar detXd = TacsShellComputeDispGrad<vars_per_node, basis>(
        pt, Xpts, vars, fn, d, Xxi, n0, T, XdinvT, XdinvzT, u0x, u1x);
    detXd *= weight;

    // Evaluate the tying components of the strain
    TacsScalar gty[6];  // The symmetric components of the tying strain
    basis::interpTyingStrain(pt, ety, gty);

    // Compute the symmetric parts of the tying strain
    TacsScalar e0ty[6];  // e0ty = XdinvT^{T}*gty*XdinvT
    mat3x3SymmTransformTranspose(XdinvT, gty, e0ty);

    // Compute the set of strain components
    TacsScalar e[9];  // The components of the strain
    model::evalStrain(u0x, u1x, e0ty, e);
    e[8] = et;

    // Compute the tangent stiffness matrix
    TacsScalar Cs[TACSShellConstitutive::NUM_TANGENT_STIFFNESS_ENTRIES];
    con->evalTangentStiffness(elemIndex, pt, X, Cs);

    TacsScalar drill;
    const TacsScalar *A, *B, *D, *As;
    TACSShellConstitutive::extractTangentStiffness(Cs, &A, &B, &D, &As, &drill);

    // Compute the stress based on the tangent stiffness
    TacsScalar s[9];
    TACSShellConstitutive::computeStress(A, B, D, As, drill, e, s);

    // Compute the derivative of the product of the stress and strain
    // with respect to u0x, u1x and e0ty
    TacsScalar du0x[9], du1x[9], de0ty[6];
    model::evalStrainSens(detXd, s, u0x, u1x, du0x, du1x, de0ty);

    TacsScalar d2u0x[81], d2u1x[81], d2u0xu1x[81];
    TacsScalar d2e0ty[36], d2e0tyu0x[54], d2e0tyu1x[54];
    model::evalStrainHessian(alpha * detXd, s, Cs, u0x, u1x, e0ty, d2u0x, d2u1x,
                             d2u0xu1x, d2e0ty, d2e0tyu0x, d2e0tyu1x);

    // Add the contributions to the residual from du0x and du1x
    TacsScalar det = detXd * s[8];
    basis::template addInterpFieldsTranspose<1, 1>(pt, &det, detn);

    TacsShellAddDispGradSens<vars_per_node, basis>(pt, T, XdinvT, XdinvzT, du0x,
                                                   du1x, res, dd);

    // Add the contribution from the drilling stiffness
    TacsScalar d2et = detXd * alpha * Cs[21];
    basis::template addInterpFieldsOuterProduct<1, 1, 1, 1>(pt, &d2et, d2etn);

    // Add the contributions to the residual from du0x, du1x and dCt
    TacsShellAddDispGradHessian<vars_per_node, basis>(
        pt, T, XdinvT, XdinvzT, d2u0x, d2u1x, d2u0xu1x, mat, d2d, d2du);

    // Compute the of the tying strain w.r.t. derivative w.r.t. the coefficients
    TacsScalar dgty[6], d2gty[36];
    mat3x3SymmTransformTransSens(XdinvT, de0ty, dgty);
    mat3x3SymmTransformTransHessian(XdinvT, d2e0ty, d2gty);

    // Evaluate the tying strain
    basis::addInterpTyingStrainTranspose(pt, dgty, dety);
    basis::addInterpTyingStrainHessian(pt, d2gty, d2ety);

    // Add the coupling between the displacement and tying strain
    TacsShellAddTyingDispCoupling<basis>(pt, T, XdinvT, XdinvzT, d2e0tyu0x,
                                         d2e0tyu1x, d2etyu, d2etyd);

    // Evaluate the mass moments
    TacsScalar moments[3];
    con->evalMassMoments(elemIndex, pt, X, moments);

    // Evaluate the second time derivatives
    TacsScalar u0ddot[3], d0ddot[3];
    basis::template interpFields<vars_per_node, 3>(pt, ddvars, u0ddot);
    basis::template interpFields<3, 3>(pt, dddot, d0ddot);

    // Add the contributions to the derivative
    TacsScalar du0dot[3];
    du0dot[0] = detXd * (moments[0] * u0ddot[0] + moments[1] * d0ddot[0]);
    du0dot[1] = detXd * (moments[0] * u0ddot[1] + moments[1] * d0ddot[1]);
    du0dot[2] = detXd * (moments[0] * u0ddot[2] + moments[1] * d0ddot[2]);
    if (res) {
      basis::template addInterpFieldsTranspose<vars_per_node, 3>(pt, du0dot,
                                                                 res);
    }

    TacsScalar dd0dot[3];
    dd0dot[0] = detXd * (moments[1] * u0ddot[0] + moments[2] * d0ddot[0]);
    dd0dot[1] = detXd * (moments[1] * u0ddot[1] + moments[2] * d0ddot[1]);
    dd0dot[2] = detXd * (moments[1] * u0ddot[2] + moments[2] * d0ddot[2]);
    basis::template addInterpFieldsTranspose<3, 3>(pt, dd0dot, dd);

    TacsScalar d2u0dot[9];
    memset(d2u0dot, 0, 9 * sizeof(TacsScalar));
    d2u0dot[0] = d2u0dot[4] = d2u0dot[8] = gamma * detXd * moments[0];
    basis::template addInterpFieldsOuterProduct<vars_per_node, vars_per_node, 3,
                                                3>(pt, d2u0dot, mat);

    TacsScalar d2Td[9];
    memset(d2Td, 0, 9 * sizeof(TacsScalar));
    d2Td[0] = d2Td[4] = d2Td[8] = detXd * moments[2];
    basis::template addInterpFieldsOuterProduct<3, 3, 3, 3>(pt, d2Td, d2Tdotd);

    d2Td[0] = d2Td[4] = d2Td[8] = detXd * moments[1];
    basis::template addInterpFieldsOuterProduct<3, 3, 3, 3>(pt, d2Td, d2Tdotu);
  }

  // Add the contribution to the residual from the drill strain
  TacsShellAddDrillStrainHessian<vars_per_node, offset, basis, director, model>(
      Xdn, fn, vars, XdinvTn, Tn, u0xn, Ctn, detn, d2etn, res, mat);

  // Add the residual from the tying strain
  model::template addComputeTyingStrainTranspose<vars_per_node, basis>(
      Xpts, fn, vars, d, dety, res, dd);

  // Add the second order terms from the tying strain
  model::template addComputeTyingStrainHessian<vars_per_node, basis>(
      alpha, Xpts, fn, vars, d, dety, d2ety, d2etyu, d2etyd, mat, d2d, d2du);

  // Add the contributions to the stiffness matrix
  director::template addDirectorJacobian<vars_per_node, offset, num_nodes>(
      alpha, beta, gamma, vars, dvars, ddvars, fn, dd, d2Tdotd, d2Tdotu, d2d,
      d2du, res, mat);

  // Add the constraint associated with the rotational parametrization (if any)
  director::template addRotationConstrJacobian<vars_per_node, offset,
                                               num_nodes>(alpha, vars, res,
                                                          mat);
}

template <class quadrature, class basis, class director, class model>
void TACSShellElement<quadrature, basis, director, model>::getMatType(
    ElementMatrixType matType, int elemIndex, double time,
    const TacsScalar Xpts[], const TacsScalar vars[], TacsScalar mat[]) {
  memset(mat, 0,
         sizeof(TacsScalar) * vars_per_node * num_nodes * vars_per_node *
             num_nodes);
  TacsScalar alpha, beta, gamma;
  alpha = beta = gamma = 0.0;
  // Create dummy zero vector for dvars and ddvars
  TacsScalar zeros[vars_per_node * num_nodes];
  memset(zeros, 0, sizeof(TacsScalar) * vars_per_node * num_nodes);

  // Set alpha or gamma based on if this is a stiffness or mass matrix
  if (matType == TACS_STIFFNESS_MATRIX) {
    alpha = 1.0;
  } else if (matType == TACS_MASS_MATRIX) {
    gamma = 1.0;
  } else {  // TACS_GEOMETRIC_STIFFNESS_MATRIX
    // Approximate geometric stiffness using directional derivative of
    // tangential stiffness projected along path of current state vars
    alpha = 1.0;

    // deriv direction
    const TacsScalar *path = vars;

    // Compute the number of quadrature points
    const int nquad = quadrature::getNumQuadraturePoints();

    // Derivative of the director field
    TacsScalar dd[dsize];
    memset(dd, 0, dsize * sizeof(TacsScalar));

    // Second derivatives required for the director
    TacsScalar d2d[dsize * dsize], d2du[usize * dsize];
    TacsScalar d2dd[dsize * dsize], d2dud[usize * dsize];
    TacsScalar d2Tdotd[dsize * dsize], d2Tdotu[usize * dsize];
    memset(d2d, 0, sizeof(TacsScalar) * dsize * dsize);
    memset(d2du, 0, sizeof(TacsScalar) * usize * dsize);
    memset(d2dd, 0, sizeof(TacsScalar) * dsize * dsize);
    memset(d2dud, 0, sizeof(TacsScalar) * usize * dsize);
    memset(d2Tdotd, 0, sizeof(TacsScalar) * dsize * dsize);
    memset(d2Tdotu, 0, sizeof(TacsScalar) * usize * dsize);

    // Zero the contributions to the tying strain derivatives
    TacsScalar dety[basis::NUM_TYING_POINTS];
    TacsScalar d2ety[basis::NUM_TYING_POINTS * basis::NUM_TYING_POINTS];
    TacsScalar d2etyu[basis::NUM_TYING_POINTS * usize];
    TacsScalar d2etyd[basis::NUM_TYING_POINTS * dsize];
    TacsScalar dety_d[basis::NUM_TYING_POINTS];
    TacsScalar d2ety_d[basis::NUM_TYING_POINTS * basis::NUM_TYING_POINTS];
    TacsScalar d2etyud[basis::NUM_TYING_POINTS * usize];
    TacsScalar d2etydd[basis::NUM_TYING_POINTS * dsize];
    memset(dety, 0, basis::NUM_TYING_POINTS * sizeof(TacsScalar));
    memset(
        d2ety, 0,
        basis::NUM_TYING_POINTS * basis::NUM_TYING_POINTS * sizeof(TacsScalar));
    memset(d2etyu, 0, basis::NUM_TYING_POINTS * usize * sizeof(TacsScalar));
    memset(d2etyd, 0, basis::NUM_TYING_POINTS * dsize * sizeof(TacsScalar));
    memset(dety_d, 0, basis::NUM_TYING_POINTS * sizeof(TacsScalar));
    memset(
        d2ety_d, 0,
        basis::NUM_TYING_POINTS * basis::NUM_TYING_POINTS * sizeof(TacsScalar));
    memset(d2etyud, 0, basis::NUM_TYING_POINTS * usize * sizeof(TacsScalar));
    memset(d2etydd, 0, basis::NUM_TYING_POINTS * dsize * sizeof(TacsScalar));

    // Compute the node normal directions
    TacsScalar fn[3 * num_nodes], Xdn[9 * num_nodes];
    TacsShellComputeNodeNormals<basis>(Xpts, fn, Xdn);

    // Compute the drill strain penalty at each node
    TacsScalar etn[num_nodes], etnd[num_nodes], detn[num_nodes],
        detnd[num_nodes];
    TacsScalar d2etn[num_nodes * num_nodes];
    memset(detn, 0, num_nodes * sizeof(TacsScalar));
    memset(d2etn, 0, sizeof(TacsScalar) * num_nodes * num_nodes);
    memset(detnd, 0, num_nodes * sizeof(TacsScalar));

    // Store information about the transformation and derivatives at each node
    // for the drilling degrees of freedom
    TacsScalar XdinvTn[9 * num_nodes], Tn[9 * num_nodes];
    TacsScalar u0xn[9 * num_nodes], Ctn[csize];
    TacsShellComputeDrillStrainDeriv<vars_per_node, offset, basis, director,
                                     model>(transform, Xdn, fn, zeros, path,
                                            XdinvTn, Tn, u0xn, Ctn, etn, etnd);

    TacsScalar d[dsize], ddot[dsize], dddot[dsize];
    director::template computeDirectorRatesDeriv<vars_per_node, offset,
                                                 num_nodes>(
        zeros, zeros, zeros, path, fn, d, ddot, dddot, dd);

    // Set the total number of tying points needed for this element
    TacsScalar ety[basis::NUM_TYING_POINTS], etyd[basis::NUM_TYING_POINTS];
    if (typeid(model) == typeid(TACSShellLinearModel)) {
      TACSShellNonlinearModel::template computeTyingStrainDeriv<vars_per_node,
                                                                basis>(
          Xpts, fn, zeros, d, path, dd, ety, etyd);
    } else if (typeid(model) == typeid(TACSShellInplaneLinearModel)) {
      TACSShellInplaneNonlinearModel::template computeTyingStrainDeriv<
          vars_per_node, basis>(Xpts, fn, zeros, d, path, dd, ety, etyd);
    } else {
      model::template computeTyingStrainDeriv<vars_per_node, basis>(
          Xpts, fn, zeros, d, path, dd, ety, etyd);
    }

    // Loop over each quadrature point and add the residual contribution
    for (int quad_index = 0; quad_index < nquad; quad_index++) {
      // Get the quadrature weight
      double pt[3];
      double weight = quadrature::getQuadraturePoint(quad_index, pt);

      // Compute X, X,xi and the interpolated normal n0
      TacsScalar X[3], Xxi[6], n0[3], T[9], et, etd;
      basis::template interpFields<3, 3>(pt, Xpts, X);
      basis::template interpFieldsGrad<3, 3>(pt, Xpts, Xxi);
      basis::template interpFields<3, 3>(pt, fn, n0);
      basis::template interpFields<1, 1>(pt, etn, &et);
      basis::template interpFields<1, 1>(pt, etnd, &etd);

      // Compute the transformation at the quadrature point
      transform->computeTransform(Xxi, n0, T);

      // Evaluate the displacement gradient at the point
      TacsScalar XdinvT[9], XdinvzT[9];
      TacsScalar u0x[9], u1x[9], u0xd[9], u1xd[9];
      TacsScalar detXd = TacsShellComputeDispGradDeriv<vars_per_node, basis>(
          pt, Xpts, zeros, fn, d, Xxi, n0, T, path, dd, XdinvT, XdinvzT, u0x,
          u1x, u0xd, u1xd);
      detXd *= weight;

      // Evaluate the tying components of the strain
      TacsScalar gty[6],
          gtyd[6];  // The symmetric components of the tying strain
      basis::interpTyingStrain(pt, ety, gty);
      basis::interpTyingStrain(pt, etyd, gtyd);

      // Compute the symmetric parts of the tying strain
      TacsScalar e0ty[6], e0tyd[6];  // e0ty = XdinvT^{T}*gty*XdinvT
      mat3x3SymmTransformTranspose(XdinvT, gty, e0ty);
      mat3x3SymmTransformTranspose(XdinvT, gtyd, e0tyd);

      // Compute the set of strain components
      TacsScalar e[9];   // The components of the strain
      TacsScalar ed[9];  // The directional derivative components of the strain
      if (typeid(model) == typeid(TACSShellLinearModel)) {
        TACSShellNonlinearModel::evalStrainDeriv(u0x, u1x, e0ty, u0xd, u1xd,
                                                 e0tyd, e, ed);
      } else if (typeid(model) == typeid(TACSShellInplaneLinearModel)) {
        TACSShellInplaneNonlinearModel::evalStrainDeriv(u0x, u1x, e0ty, u0xd,
                                                        u1xd, e0tyd, e, ed);
      } else {
        model::evalStrainDeriv(u0x, u1x, e0ty, u0xd, u1xd, e0tyd, e, ed);
      }
      e[8] = et;
      ed[8] = etd;

      // Compute the tangent stiffness matrix
      TacsScalar Cs[TACSShellConstitutive::NUM_TANGENT_STIFFNESS_ENTRIES];
      con->evalTangentStiffness(elemIndex, pt, X, Cs);

      TacsScalar drill;
      const TacsScalar *A, *B, *D, *As;
      TACSShellConstitutive::extractTangentStiffness(Cs, &A, &B, &D, &As,
                                                     &drill);

      // Compute the stress based on the tangent stiffness
      TacsScalar s[9], sd[9];
      TACSShellConstitutive::computeStress(A, B, D, As, drill, e, s);
      TACSShellConstitutive::computeStress(A, B, D, As, drill, ed, sd);

      // Compute the derivative of the product of the stress and strain
      // with respect to u0x, u1x and e0ty
      TacsScalar du0x[9], du1x[9], de0ty[6], du0xd[9], du1xd[9], de0tyd[6];
      if (typeid(model) == typeid(TACSShellLinearModel)) {
        TACSShellNonlinearModel::evalStrainSensDeriv(
            detXd, s, u0x, u1x, sd, u0xd, u1xd, du0x, du1x, de0ty, du0xd, du1xd,
            de0tyd);
      } else if (typeid(model) == typeid(TACSShellInplaneLinearModel)) {
        TACSShellInplaneNonlinearModel::evalStrainSensDeriv(
            detXd, s, u0x, u1x, sd, u0xd, u1xd, du0x, du1x, de0ty, du0xd, du1xd,
            de0tyd);
      } else {
        model::evalStrainSensDeriv(detXd, s, u0x, u1x, sd, u0xd, u1xd, du0x,
                                   du1x, de0ty, du0xd, du1xd, de0tyd);
      }

      TacsScalar d2u0x[81], d2u1x[81], d2u0xu1x[81];
      TacsScalar d2e0ty[36], d2e0tyu0x[54], d2e0tyu1x[54];
      TacsScalar d2u0xd[81], d2u1xd[81], d2u0xu1xd[81];
      TacsScalar d2e0tyd[36], d2e0tyu0xd[54], d2e0tyu1xd[54];
      if (typeid(model) == typeid(TACSShellLinearModel)) {
        TACSShellNonlinearModel::evalStrainHessianDeriv(
            alpha * detXd, s, Cs, u0x, u1x, e0ty, sd, u0xd, u1xd, e0tyd, d2u0x,
            d2u1x, d2u0xu1x, d2e0ty, d2e0tyu0x, d2e0tyu1x, d2u0xd, d2u1xd,
            d2u0xu1xd, d2e0tyd, d2e0tyu0xd, d2e0tyu1xd);
      } else if (typeid(model) == typeid(TACSShellInplaneLinearModel)) {
        TACSShellInplaneNonlinearModel::evalStrainHessianDeriv(
            alpha * detXd, s, Cs, u0x, u1x, e0ty, sd, u0xd, u1xd, e0tyd, d2u0x,
            d2u1x, d2u0xu1x, d2e0ty, d2e0tyu0x, d2e0tyu1x, d2u0xd, d2u1xd,
            d2u0xu1xd, d2e0tyd, d2e0tyu0xd, d2e0tyu1xd);
      } else {
        model::evalStrainHessianDeriv(
            alpha * detXd, s, Cs, u0x, u1x, e0ty, sd, u0xd, u1xd, e0tyd, d2u0x,
            d2u1x, d2u0xu1x, d2e0ty, d2e0tyu0x, d2e0tyu1x, d2u0xd, d2u1xd,
            d2u0xu1xd, d2e0tyd, d2e0tyu0xd, d2e0tyu1xd);
      }

      // Add the contributions to the residual from du0x and du1x
      TacsScalar det = detXd * s[8];
      basis::template addInterpFieldsTranspose<1, 1>(pt, &det, detn);
      TacsScalar detd = detXd * sd[8];
      basis::template addInterpFieldsTranspose<1, 1>(pt, &detd, detnd);

      // Add the contribution from the drilling stiffness
      TacsScalar d2et = detXd * alpha * Cs[21];
      basis::template addInterpFieldsOuterProduct<1, 1, 1, 1>(pt, &d2et, d2etn);

      // Add the contributions to the residual from du0x, du1x and dCt
      TacsShellAddDispGradHessian<vars_per_node, basis>(
          pt, T, XdinvT, XdinvzT, d2u0x, d2u1x, d2u0xu1x, NULL, d2d, d2du);
      TacsShellAddDispGradHessian<vars_per_node, basis>(
          pt, T, XdinvT, XdinvzT, d2u0xd, d2u1xd, d2u0xu1xd, mat, d2dd, d2dud);

      // Compute the of the tying strain w.r.t. derivative w.r.t. the
      // coefficients
      TacsScalar dgty[6], d2gty[36], dgtyd[6], d2gtyd[36];
      mat3x3SymmTransformTransSens(XdinvT, de0ty, dgty);
      mat3x3SymmTransformTransHessian(XdinvT, d2e0ty, d2gty);
      mat3x3SymmTransformTransSens(XdinvT, de0tyd, dgtyd);
      mat3x3SymmTransformTransHessian(XdinvT, d2e0tyd, d2gtyd);

      // Evaluate the tying strain
      basis::addInterpTyingStrainTranspose(pt, dgty, dety);
      basis::addInterpTyingStrainHessian(pt, d2gty, d2ety);
      basis::addInterpTyingStrainTranspose(pt, dgtyd, dety_d);
      basis::addInterpTyingStrainHessian(pt, d2gtyd, d2ety_d);

      // Add the coupling between the displacement and tying strain
      TacsShellAddTyingDispCoupling<basis>(pt, T, XdinvT, XdinvzT, d2e0tyu0x,
                                           d2e0tyu1x, d2etyu, d2etyd);
      TacsShellAddTyingDispCoupling<basis>(pt, T, XdinvT, XdinvzT, d2e0tyu0xd,
                                           d2e0tyu1xd, d2etyud, d2etydd);
    }

    // Add the second order terms from the tying strain
    if (typeid(model) == typeid(TACSShellLinearModel)) {
      TACSShellNonlinearModel::template addComputeTyingStrainHessianDeriv<
          vars_per_node, basis>(alpha, Xpts, fn, zeros, d, dety, d2ety, d2etyu,
                                d2etyd, path, dd, dety_d, d2ety_d, d2etyud,
                                d2etydd, NULL, d2d, d2du, mat, d2dd, d2dud);
    } else if (typeid(model) == typeid(TACSShellInplaneLinearModel)) {
      TACSShellInplaneNonlinearModel::
          template addComputeTyingStrainHessianDeriv<vars_per_node, basis>(
              alpha, Xpts, fn, zeros, d, dety, d2ety, d2etyu, d2etyd, path, dd,
              dety_d, d2ety_d, d2etyud, d2etydd, NULL, d2d, d2du, mat, d2dd,
              d2dud);
    } else {
      model::template addComputeTyingStrainHessianDeriv<vars_per_node, basis>(
          alpha, Xpts, fn, zeros, d, dety, d2ety, d2etyu, d2etyd, path, dd,
          dety_d, d2ety_d, d2etyud, d2etydd, NULL, d2d, d2du, mat, d2dd, d2dud);
    }

    // Add the contributions to the stiffness matrix
    director::template addDirectorJacobian<vars_per_node, offset, num_nodes>(
        alpha, beta, gamma, path, zeros, zeros, fn, dd, d2Tdotd, d2Tdotu, d2dd,
        d2dud, NULL, mat);

    return;
  }
  // Add appropriate Jacobian to matrix
  addJacobian(elemIndex, time, alpha, beta, gamma, Xpts, vars, zeros, zeros,
              NULL, mat);
}

template <class quadrature, class basis, class director, class model>
void TACSShellElement<quadrature, basis, director, model>::addAdjResProduct(
    int elemIndex, double time, TacsScalar scale, const TacsScalar psi[],
    const TacsScalar Xpts[], const TacsScalar vars[], const TacsScalar dvars[],
    const TacsScalar ddvars[], int dvLen, TacsScalar dfdx[]) {
  // Compute the number of quadrature points
  const int nquad = quadrature::getNumQuadraturePoints();

  // Compute the node normal directions
  TacsScalar fn[3 * num_nodes], Xdn[9 * num_nodes];
  TacsShellComputeNodeNormals<basis>(Xpts, fn, Xdn);

  // Store information about the transformation and derivatives at each node for
  // the drilling degrees of freedom
  TacsScalar etn[num_nodes], etnd[num_nodes];
  TacsScalar XdinvTn[9 * num_nodes], Tn[9 * num_nodes];
  TacsScalar u0xn[9 * num_nodes], Ctn[csize];
  TacsShellComputeDrillStrainDeriv<vars_per_node, offset, basis, director,
                                   model>(transform, Xdn, fn, vars, psi,
                                          XdinvTn, Tn, u0xn, Ctn, etn, etnd);

  // Compute the director rates and their derivatives
  TacsScalar d[dsize], ddot[dsize], dddot[dsize], dd[dsize];
  director::template computeDirectorRatesDeriv<vars_per_node, offset,
                                               num_nodes>(
      vars, dvars, ddvars, psi, fn, d, ddot, dddot, dd);

  // Set the total number of tying points needed for this element
  TacsScalar ety[basis::NUM_TYING_POINTS], etyd[basis::NUM_TYING_POINTS];
  model::template computeTyingStrainDeriv<vars_per_node, basis>(
      Xpts, fn, vars, d, psi, dd, ety, etyd);

  // Loop over each quadrature point and add the residual contribution
  for (int quad_index = 0; quad_index < nquad; quad_index++) {
    // Get the quadrature weight
    double pt[3];
    double weight = quadrature::getQuadraturePoint(quad_index, pt);

    // Compute X, X,xi and the interpolated normal n0
    TacsScalar X[3], Xxi[6], n0[3], T[9], et, etd;
    basis::template interpFields<3, 3>(pt, Xpts, X);
    basis::template interpFieldsGrad<3, 3>(pt, Xpts, Xxi);
    basis::template interpFields<3, 3>(pt, fn, n0);
    basis::template interpFields<1, 1>(pt, etn, &et);
    basis::template interpFields<1, 1>(pt, etnd, &etd);

    // Compute the transformation at the quadrature point
    transform->computeTransform(Xxi, n0, T);

    // Evaluate the displacement gradient at the point
    TacsScalar XdinvT[9], XdinvzT[9];
    TacsScalar u0x[9], u1x[9], u0xd[9], u1xd[9];
    TacsScalar detXd = TacsShellComputeDispGradDeriv<vars_per_node, basis>(
        pt, Xpts, vars, fn, d, Xxi, n0, T, psi, dd, XdinvT, XdinvzT, u0x, u1x,
        u0xd, u1xd);
    detXd *= weight;

    // Evaluate the tying components of the strain
    TacsScalar gty[6], gtyd[6];  // The symmetric components of the tying strain
    basis::interpTyingStrain(pt, ety, gty);
    basis::interpTyingStrain(pt, etyd, gtyd);

    // Compute the symmetric parts of the tying strain
    TacsScalar e0ty[6], e0tyd[6];  // e0ty = XdinvT^{T}*gty*XdinvT
    mat3x3SymmTransformTranspose(XdinvT, gty, e0ty);
    mat3x3SymmTransformTranspose(XdinvT, gtyd, e0tyd);

    // Compute the set of strain components
    TacsScalar e[9];   // The components of the strain
    TacsScalar ed[9];  // The directional derivative components of the strain
    model::evalStrainDeriv(u0x, u1x, e0ty, u0xd, u1xd, e0tyd, e, ed);
    e[8] = et;
    ed[8] = etd;

    // The directional derivative of the strain along the adjoint direction
    con->addStressDVSens(elemIndex, scale * detXd, pt, X, e, ed, dvLen, dfdx);

    // Evaluate the second time derivatives
    TacsScalar u0ddot[3], d0ddot[3];
    basis::template interpFields<vars_per_node, 3>(pt, ddvars, u0ddot);
    basis::template interpFields<3, 3>(pt, dddot, d0ddot);

    TacsScalar du0ddot[3], dd0ddot[3];
    basis::template interpFields<vars_per_node, 3>(pt, psi, du0ddot);
    basis::template interpFields<3, 3>(pt, dd, dd0ddot);

    TacsScalar coef[3];
    coef[0] = scale * detXd * vec3Dot(u0ddot, du0ddot);
    coef[1] =
        scale * detXd * (vec3Dot(u0ddot, dd0ddot) + vec3Dot(du0ddot, d0ddot));
    coef[2] = scale * detXd * vec3Dot(d0ddot, dd0ddot);

    // Add the contribution from the dynamics
    con->addMassMomentsDVSens(elemIndex, pt, X, coef, dvLen, dfdx);
  }
}

template <class quadrature, class basis, class director, class model>
void TACSShellElement<quadrature, basis, director, model>::addAdjResXptProduct(
    int elemIndex, double time, TacsScalar scale, const TacsScalar psi[],
    const TacsScalar Xpts[], const TacsScalar vars[], const TacsScalar dvars[],
    const TacsScalar ddvars[], TacsScalar fXptSens[]) {
  // Compute the number of quadrature points
  const int nquad = quadrature::getNumQuadraturePoints();

  // Compute the node normal directions
  TacsScalar fn[3 * num_nodes], Xdn[9 * num_nodes];
  TacsShellComputeNodeNormals<basis>(Xpts, fn, Xdn);

  // Accumulator for the nodal frame-normal-direction sensitivity, closed at
  // the end via TacsShellAddNodeNormalsSens
  TacsScalar dfn[3 * num_nodes];
  memset(dfn, 0, 3 * num_nodes * sizeof(TacsScalar));

  // Store information about the transformation and derivatives at each node
  // for the drilling degrees of freedom
  TacsScalar etn[num_nodes], etnd[num_nodes];
  TacsScalar XdinvTn[9 * num_nodes], Tn[9 * num_nodes];
  TacsScalar u0xn[9 * num_nodes], Ctn[csize];
  TacsShellComputeDrillStrainDeriv<vars_per_node, offset, basis, director,
                                   model>(transform, Xdn, fn, vars, psi,
                                          XdinvTn, Tn, u0xn, Ctn, etn, etnd);

  // Compute the director rates and their derivatives
  TacsScalar d[dsize], ddot[dsize], dddot[dsize], dd[dsize];
  director::template computeDirectorRatesDeriv<vars_per_node, offset,
                                               num_nodes>(
      vars, dvars, ddvars, psi, fn, d, ddot, dddot, dd);

  // Set the total number of tying points needed for this element
  TacsScalar ety[basis::NUM_TYING_POINTS], etyd[basis::NUM_TYING_POINTS];
  model::template computeTyingStrainDeriv<vars_per_node, basis>(
      Xpts, fn, vars, d, psi, dd, ety, etyd);

  // Xpts-direction accumulators for the director field: dd_xpt is the
  // primal-direction seed, dd_xpt_psi is the psi-direction seed.
  TacsScalar dd_xpt[dsize], dd_xpt_psi[dsize];
  memset(dd_xpt, 0, dsize * sizeof(TacsScalar));
  memset(dd_xpt_psi, 0, dsize * sizeof(TacsScalar));

  // Xpts-direction accumulator for the *acceleration*-direction director
  // field (dddot, a director-class-specific function of vars/dvars/ddvars),
  // needed by the dynamics/rotary-inertia term below.
  TacsScalar dd_xpt_ddot[dsize];
  memset(dd_xpt_ddot, 0, dsize * sizeof(TacsScalar));

  // Reverse-mode adjoint seed accumulators for the tying strain (primal and
  // psi-direction)
  TacsScalar dety[basis::NUM_TYING_POINTS], dety_psi[basis::NUM_TYING_POINTS];
  memset(dety, 0, basis::NUM_TYING_POINTS * sizeof(TacsScalar));
  memset(dety_psi, 0, basis::NUM_TYING_POINTS * sizeof(TacsScalar));

  // Reverse-mode adjoint seed accumulators for the drill strain (primal and
  // psi-direction)
  TacsScalar detn_c2[num_nodes], detn_c1[num_nodes];
  memset(detn_c2, 0, num_nodes * sizeof(TacsScalar));
  memset(detn_c1, 0, num_nodes * sizeof(TacsScalar));

  // Loop over each quadrature point and add the residual contribution
  for (int quad_index = 0; quad_index < nquad; quad_index++) {
    // Get the quadrature weight
    double pt[3];
    double weight = quadrature::getQuadraturePoint(quad_index, pt);

    // Compute X, X,xi and the interpolated normal n0
    TacsScalar X[3], Xxi[6], n0[3], T[9], et, etd;
    basis::template interpFields<3, 3>(pt, Xpts, X);
    basis::template interpFieldsGrad<3, 3>(pt, Xpts, Xxi);
    basis::template interpFields<3, 3>(pt, fn, n0);
    basis::template interpFields<1, 1>(pt, etn, &et);
    basis::template interpFields<1, 1>(pt, etnd, &etd);

    // Compute the transformation at the quadrature point
    transform->computeTransform(Xxi, n0, T);

    // Evaluate the displacement gradient at the point
    TacsScalar XdinvT[9], XdinvzT[9];
    TacsScalar u0x[9], u1x[9], u0xd[9], u1xd[9];
    TacsScalar detXd = TacsShellComputeDispGradDeriv<vars_per_node, basis>(
        pt, Xpts, vars, fn, d, Xxi, n0, T, psi, dd, XdinvT, XdinvzT, u0x, u1x,
        u0xd, u1xd);
    detXd *= weight;

    // Evaluate the tying components of the strain
    TacsScalar gty[6], gtyd[6];  // The symmetric components of the tying
                                 // strain (primal and psi-direction)
    basis::interpTyingStrain(pt, ety, gty);
    basis::interpTyingStrain(pt, etyd, gtyd);

    // Compute the symmetric parts of the tying strain
    TacsScalar e0ty[6], e0tyd[6];  // e0ty = XdinvT^{T}*gty*XdinvT
    mat3x3SymmTransformTranspose(XdinvT, gty, e0ty);
    mat3x3SymmTransformTranspose(XdinvT, gtyd, e0tyd);

    // Compute the set of strain components
    TacsScalar e[9];   // The components of the strain
    TacsScalar ed[9];  // The directional derivative components of the strain
    model::evalStrainDeriv(u0x, u1x, e0ty, u0xd, u1xd, e0tyd, e, ed);
    e[8] = et;
    ed[8] = etd;

    // Compute the stresses corresponding to the primal and psi-direction
    // strains (stress is linear in strain for a fixed tangent stiffness)
    TacsScalar s[9], sd[9];
    con->evalStress(elemIndex, pt, X, e, s);
    con->evalStress(elemIndex, pt, X, ed, sd);

    // Reverse-mode seeds on the drill strain at this quadrature point
    TacsScalar det_c2 = scale * detXd * sd[8];
    basis::template addInterpFieldsTranspose<1, 1>(pt, &det_c2, detn_c2);
    TacsScalar det_c1 = scale * detXd * s[8];
    basis::template addInterpFieldsTranspose<1, 1>(pt, &det_c1, detn_c1);

    // The seed on detXd from the strain-energy-like term
    TacsScalar ddetXd_total =
        scale * (e[0] * sd[0] + e[1] * sd[1] + e[2] * sd[2] + e[3] * sd[3] +
                 e[4] * sd[4] + e[5] * sd[5] + e[6] * sd[6] + e[7] * sd[7] +
                 e[8] * sd[8]);

    // Evaluate the second time derivatives and add the dynamics contribution
    // to the seed on detXd (detXd's own Xpts-dependence
    TacsScalar u0ddot[3], d0ddot[3];
    basis::template interpFields<vars_per_node, 3>(pt, ddvars, u0ddot);
    basis::template interpFields<3, 3>(pt, dddot, d0ddot);

    TacsScalar du0ddot[3], dd0ddot[3];
    basis::template interpFields<vars_per_node, 3>(pt, psi, du0ddot);
    basis::template interpFields<3, 3>(pt, dd, dd0ddot);

    TacsScalar moments[3];
    con->evalMassMoments(elemIndex, pt, X, moments);

    ddetXd_total +=
        scale *
        (moments[0] * vec3Dot(u0ddot, du0ddot) +
         moments[1] * (vec3Dot(u0ddot, dd0ddot) + vec3Dot(du0ddot, d0ddot)) +
         moments[2] * vec3Dot(d0ddot, dd0ddot));

    // The rotary-inertia moments (moments[1], moments[2]) couple through the
    // director-derivative fields d0ddot/dd0ddot, which themselves depend on
    // fn (hence Xpts) via crossProduct(rotation-dof, fn).
    TacsScalar seed_dd0ddot[3], seed_d0ddot[3];
    for (int i = 0; i < 3; i++) {
      seed_dd0ddot[i] =
          scale * detXd * (moments[1] * u0ddot[i] + moments[2] * d0ddot[i]);
      seed_d0ddot[i] =
          scale * detXd * (moments[1] * du0ddot[i] + moments[2] * dd0ddot[i]);
    }
    // dd0ddot = interpFields(dd) is the psi-direction rate field -- the same
    // field already closed via dd_xpt_psi/addDirectorRefNormalSens's ddpsi
    // slot, so its seed accumulates into that same buffer.
    basis::template addInterpFieldsTranspose<3, 3>(pt, seed_dd0ddot,
                                                   dd_xpt_psi);
    // d0ddot = interpFields(dddot) is the ddvars-direction acceleration
    // field -- distinct from both the vars- and psi-direction fields, so it
    // needs its own buffer, closed post-loop below.
    basis::template addInterpFieldsTranspose<3, 3>(pt, seed_d0ddot,
                                                   dd_xpt_ddot);

    TacsScalar dXxi[6], dn0[3], dT[9];
    memset(dXxi, 0, sizeof(dXxi));
    memset(dn0, 0, sizeof(dn0));
    memset(dT, 0, sizeof(dT));

    // Seeds on the displacement gradients from e^{T}*sd + ed^{T}*s: the
    // psi-direction gradients (du0xd, du1xd, de0tyd) are seeded by s alone,
    // the primal gradients (du0x, du1x, de0ty) by sd and, through the
    // bilinear part of ed, by s
    TacsScalar du0x[9], du1x[9], de0ty[6];
    TacsScalar du0xd[9], du1xd[9], de0tyd[6];
    model::evalStrainSensDeriv(scale * detXd, s, u0x, u1x, sd, u0xd, u1xd,
                               du0xd, du1xd, de0tyd, du0x, du1x, de0ty);

    // Seed on XdinvT from the tying strain transform
    // (e0ty = XdinvT^{T}*gty*XdinvT, e0tyd = XdinvT^{T}*gtyd*XdinvT)
    TacsScalar dXdinvT[9];
    memset(dXdinvT, 0, sizeof(dXdinvT));
    TacsShellAddTyingStrainXdinvTSens(gty, de0ty, XdinvT, dXdinvT);
    TacsShellAddTyingStrainXdinvTSens(gtyd, de0tyd, XdinvT, dXdinvT);

    TacsShellAddDispGradXptSens<vars_per_node, basis>(
        pt, vars, fn, d, Xxi, n0, T, XdinvT, XdinvzT, du0x, du1x, dXdinvT,
        ddetXd_total * weight, dXxi, dn0, dfn, dT, dd_xpt);

    // Tying-strain (primal-direction) contribution: accumulate the seed on
    // the tying-point strain, closed after the loop
    TacsScalar dgty[6];
    mat3x3SymmTransformTransSens(XdinvT, de0ty, dgty);
    basis::addInterpTyingStrainTranspose(pt, dgty, dety);

    TacsShellAddDispGradXptSens<vars_per_node, basis>(
        pt, psi, fn, dd, Xxi, n0, T, XdinvT, XdinvzT, du0xd, du1xd, NULL, 0.0,
        dXxi, dn0, dfn, dT, dd_xpt_psi);

    TacsScalar dgtyd[6];
    mat3x3SymmTransformTransSens(XdinvT, de0tyd, dgtyd);
    basis::addInterpTyingStrainTranspose(pt, dgtyd, dety_psi);

    // Fold the T-direction seed back onto Xxi/n0
    transform->addTransformSens(Xxi, n0, dT, dXxi, dn0);

    // Close the loop from Xxi/n0 onto the element-level Xpts output and the
    // nodal frame-normal field
    basis::template addInterpFieldsGradTranspose<3, 3>(pt, dXxi, fXptSens);
    basis::template addInterpFieldsTranspose<3, 3>(pt, dn0, dfn);
  }

  // Add the sensitivity contributions from the drilling strain (primal and
  // psi-direction).
  TacsShellAddDrillStrainXptSens<vars_per_node, offset, basis, director, model>(
      transform, Xdn, fn, vars, XdinvTn, Tn, u0xn, Ctn, detn_c2, fXptSens, dfn);
  TacsShellAddDrillStrainXptSensDeriv<vars_per_node, offset, basis, director,
                                      model>(transform, Xdn, fn, vars, psi,
                                             XdinvTn, Tn, u0xn, Ctn, detn_c1,
                                             fXptSens, dfn);

  // Add the sensitivity contributions from the tying strain (primal and
  // psi-direction). The node and frame-normal sensitivities of the
  // psi-direction tying strain are those of the primal one evaluated at
  // (psi, dd); its director sensitivities split into a part with respect to
  // dd, which the tying strain transpose at (vars, d) gives, and a part with
  // respect to d that only the nonlinear models have.
  TacsShellAddTyingStrainXptSens<vars_per_node, basis>(vars, d, dety, fXptSens,
                                                       dfn);
  TacsShellAddTyingStrainXptSens<vars_per_node, basis>(psi, dd, dety_psi,
                                                       fXptSens, dfn);
  model::template addComputeTyingStrainTranspose<vars_per_node, basis>(
      Xpts, fn, vars, d, dety, NULL, dd_xpt);
  model::template addComputeTyingStrainTranspose<vars_per_node, basis>(
      Xpts, fn, vars, d, dety_psi, NULL, dd_xpt_psi);
  model::template addTyingStrainDerivDirectorSens<vars_per_node, basis>(
      psi, dety_psi, dd_xpt);

  // Add the contributions from the derivative of the director
  director::template addDirectorRefNormalSens<vars_per_node, offset, num_nodes>(
      vars, psi, fn, dd_xpt, dd_xpt_psi, dfn);

  // Close the dynamics/rotary-inertia term's acceleration-direction seed
  // (dd_xpt_ddot, accumulated above)
  director::template addDirectorAccelRefNormalSens<vars_per_node, offset,
                                                   num_nodes>(
      vars, dvars, ddvars, fn, dd_xpt_ddot, dfn);

  // Add the contributions from the node normals
  TacsShellAddNodeNormalsSens<basis>(Xpts, dfn, fXptSens);
}

template <class quadrature, class basis, class director, class model>
void TACSShellElement<quadrature, basis, director, model>::
    addPointQuantityXptSens(int elemIndex, int quantityType, double time,
                            TacsScalar scale, int n, double pt[],
                            const TacsScalar Xpts[], const TacsScalar vars[],
                            const TacsScalar dvars[], const TacsScalar ddvars[],
                            const TacsScalar dfddetXd, const TacsScalar dfdq[],
                            TacsScalar dfdXpts[]) {
  if (quantityType == TACS_FAILURE_INDEX ||
      quantityType == TACS_STRAIN_ENERGY_DENSITY) {
    // Compute the node normal directions
    TacsScalar fn[3 * num_nodes];
    TacsShellComputeNodeNormals<basis>(Xpts, fn);

    // Accumulator for the nodal frame-normal-direction sensitivity, closed
    // at the end via TacsShellAddNodeNormalsSens
    TacsScalar dfn[3 * num_nodes];
    memset(dfn, 0, 3 * num_nodes * sizeof(TacsScalar));

    // Compute the director rates
    TacsScalar d[dsize], ddot[dsize];
    director::template computeDirectorRates<vars_per_node, offset, num_nodes>(
        vars, dvars, fn, d, ddot);

    // Set the total number of tying points needed for this element
    TacsScalar ety[basis::NUM_TYING_POINTS];
    model::template computeTyingStrain<vars_per_node, basis>(Xpts, fn, vars, d,
                                                             ety);

    // Compute X, X,xi and the interpolated normal n0
    TacsScalar X[3], Xxi[6], n0[3], T[9];
    basis::template interpFields<3, 3>(pt, Xpts, X);
    basis::template interpFieldsGrad<3, 3>(pt, Xpts, Xxi);
    basis::template interpFields<3, 3>(pt, fn, n0);

    // Compute the transformation at the quadrature point
    transform->computeTransform(Xxi, n0, T);

    // Evaluate the displacement gradient at the point
    TacsScalar XdinvT[9], XdinvzT[9];
    TacsScalar u0x[9], u1x[9];
    TacsShellComputeDispGrad<vars_per_node, basis>(
        pt, Xpts, vars, fn, d, Xxi, n0, T, XdinvT, XdinvzT, u0x, u1x);

    // Evaluate the tying components of the strain
    TacsScalar gty[6];  // The symmetric components of the tying strain
    basis::interpTyingStrain(pt, ety, gty);

    // Compute the symmetric parts of the tying strain
    TacsScalar e0ty[6];  // e0ty = XdinvT^{T}*gty*XdinvT
    mat3x3SymmTransformTranspose(XdinvT, gty, e0ty);

    // Compute the set of strain components
    TacsScalar e[9];  // The components of the strain
    model::evalStrain(u0x, u1x, e0ty, e);
    e[8] = 0.0;

    // Compute the sensitivity of the quantity w.r.t. the strain
    TacsScalar esens[9];
    if (quantityType == TACS_FAILURE_INDEX) {
      con->evalFailureStrainSens(elemIndex, pt, X, e, esens);
    } else {  // quantityType == TACS_STRAIN_ENERGY_DENSITY
      con->evalStress(elemIndex, pt, X, e, esens);
      for (int i = 0; i < 9; i++) {
        esens[i] *= 2.0;
      }
    }

    // The detXd-direction seed is always included, regardless of branch
    TacsScalar ddetXd_total = scale * dfddetXd;

    TacsScalar du0x[9], du1x[9], de0ty[6];
    model::evalStrainSens(scale * dfdq[0], esens, u0x, u1x, du0x, du1x, de0ty);

    TacsScalar dXxi[6], dn0[3], dT[9], dd[dsize];
    memset(dXxi, 0, sizeof(dXxi));
    memset(dn0, 0, sizeof(dn0));
    memset(dT, 0, sizeof(dT));
    memset(dd, 0, dsize * sizeof(TacsScalar));

    // Seed on XdinvT from the tying-strain transform
    // (e0ty = XdinvT^{T}*gty*XdinvT)
    TacsScalar dXdinvT[9];
    memset(dXdinvT, 0, sizeof(dXdinvT));
    TacsShellAddTyingStrainXdinvTSens(gty, de0ty, XdinvT, dXdinvT);

    TacsShellAddDispGradXptSens<vars_per_node, basis>(
        pt, vars, fn, d, Xxi, n0, T, XdinvT, XdinvzT, du0x, du1x, dXdinvT,
        ddetXd_total, dXxi, dn0, dfn, dT, dd);

    // Tying-strain contribution: accumulate the seed on the tying-point
    // strain, then close it into the Xpts/fn/director-field sensitivities
    TacsScalar dgty[6];
    mat3x3SymmTransformTransSens(XdinvT, de0ty, dgty);
    TacsScalar dety[basis::NUM_TYING_POINTS];
    memset(dety, 0, basis::NUM_TYING_POINTS * sizeof(TacsScalar));
    basis::addInterpTyingStrainTranspose(pt, dgty, dety);
    TacsShellAddTyingStrainXptSens<vars_per_node, basis>(vars, d, dety, dfdXpts,
                                                         dfn);
    model::template addComputeTyingStrainTranspose<vars_per_node, basis>(
        Xpts, fn, vars, d, dety, NULL, dd);

    // Add the contributions from the derivative of the director
    director::template addDirectorRefNormalSens<vars_per_node, offset,
                                                num_nodes>(vars, fn, dd, dfn);

    // transform->addTransformSens is needed here since dT is generally
    // nonzero for this branch (T enters u0x/u1x's own construction)
    transform->addTransformSens(Xxi, n0, dT, dXxi, dn0);

    basis::template addInterpFieldsGradTranspose<3, 3>(pt, dXxi, dfdXpts);
    basis::template addInterpFieldsTranspose<3, 3>(pt, dn0, dfn);

    // Add the contributions from the node normals (final step, every
    // branch touches fn/n0 in some form, even if only through detXd)
    TacsShellAddNodeNormalsSens<basis>(Xpts, dfn, dfdXpts);
    return;
  }

  if (quantityType != TACS_ELEMENT_DENSITY &&
      quantityType != TACS_ELEMENT_DISPLACEMENT &&
      quantityType != TACS_ELEMENT_DENSITY_MOMENT &&
      quantityType != TACS_ELEMENT_MOMENT_OF_INERTIA &&
      quantityType != TACS_ELEMENT_ENCLOSED_VOLUME) {
    // evalPointQuantity returns 0 for any other quantity, so there is
    // nothing to add
    return;
  }

  // Geometry-only quantities: TACS_ELEMENT_DENSITY and
  // TACS_ELEMENT_DISPLACEMENT depend on Xpts only through detXd; the other
  // three also have a direct seed on X and n0
  TacsScalar fn[3 * num_nodes];
  TacsShellComputeNodeNormals<basis>(Xpts, fn);

  TacsScalar dfn[3 * num_nodes];
  memset(dfn, 0, 3 * num_nodes * sizeof(TacsScalar));

  TacsScalar X[3], Xxi[6], n0[3];
  basis::template interpFields<3, 3>(pt, Xpts, X);
  basis::template interpFieldsGrad<3, 3>(pt, Xpts, Xxi);
  basis::template interpFields<3, 3>(pt, fn, n0);

  if (quantityType == TACS_ELEMENT_DENSITY_MOMENT) {
    // quantity[0..2] = density*X + moments[1]*n0
    TacsScalar moments[3];
    con->evalMassMoments(elemIndex, pt, X, moments);
    TacsScalar density = moments[0];

    TacsScalar dX[3], dn0_direct[3];
    for (int i = 0; i < 3; i++) {
      dX[i] = scale * dfdq[i] * density;
      dn0_direct[i] = scale * dfdq[i] * moments[1];
    }
    basis::template addInterpFieldsTranspose<3, 3>(pt, dX, dfdXpts);
    basis::template addInterpFieldsTranspose<3, 3>(pt, dn0_direct, dfn);
  } else if (quantityType == TACS_ELEMENT_MOMENT_OF_INERTIA) {
    // quantity = density*(r^{T}*r*I - r*r^{T}) + Iself*(I - nhat*nhat^{T})
    // with r = X + zcg*n0 and nhat = n0/|n0|: the transform's third axis is
    // the unit normal, so T*diag(Iself, Iself, 0)*T^{T} = Iself*(I -
    // nhat*nhat^{T}) and the transform sensitivity is not needed
    TacsScalar moments[3];
    con->evalMassMoments(elemIndex, pt, X, moments);
    TacsScalar density = moments[0];
    TacsScalar zcg = moments[1] / density;
    TacsScalar Iself = moments[2] - moments[1] * zcg;

    TacsScalar r[3], nhat[3];
    for (int i = 0; i < 3; i++) {
      r[i] = X[i] + zcg * n0[i];
      nhat[i] = n0[i];
    }
    TacsScalar nnorm = vec3Normalize(nhat);

    // The seed as a symmetric matrix, so that dfdq^{T}*quantity = F:Q
    TacsScalar F[6] = {dfdq[0], 0.5 * dfdq[1], 0.5 * dfdq[2],
                       dfdq[3], 0.5 * dfdq[4], dfdq[5]};
    TacsScalar trF = F[0] + F[3] + F[5];
    TacsScalar Fr[3], Fn[3];
    mat3x3SymmMult(F, r, Fr);
    mat3x3SymmMult(F, nhat, Fn);
    TacsScalar nFn = vec3Dot(nhat, Fn);

    TacsScalar dX[3], dn0_direct[3];
    for (int i = 0; i < 3; i++) {
      dX[i] = 2.0 * scale * density * (trF * r[i] - Fr[i]);
      dn0_direct[i] =
          zcg * dX[i] - 2.0 * scale * Iself * (Fn[i] - nFn * nhat[i]) / nnorm;
    }
    basis::template addInterpFieldsTranspose<3, 3>(pt, dX, dfdXpts);
    basis::template addInterpFieldsTranspose<3, 3>(pt, dn0_direct, dfn);
  } else if (quantityType == TACS_ELEMENT_ENCLOSED_VOLUME) {
    // quantity[0] = (X.n0)/3
    TacsScalar dX[3], dn0_direct[3];
    for (int i = 0; i < 3; i++) {
      dX[i] = scale * dfdq[0] * n0[i] / 3.0;
      dn0_direct[i] = scale * dfdq[0] * X[i] / 3.0;
    }
    basis::template addInterpFieldsTranspose<3, 3>(pt, dX, dfdXpts);
    basis::template addInterpFieldsTranspose<3, 3>(pt, dn0_direct, dfn);
  }

  // The seed on detXd, which every quantity has
  TacsScalar dXxi[6], dn0[3];
  TacsShellComputeDetXdSens(scale * dfddetXd, Xxi, n0, dXxi, dn0);
  basis::template addInterpFieldsGradTranspose<3, 3>(pt, dXxi, dfdXpts);
  basis::template addInterpFieldsTranspose<3, 3>(pt, dn0, dfn);

  // Add the contributions from the node normals
  TacsShellAddNodeNormalsSens<basis>(Xpts, dfn, dfdXpts);
}

template <class quadrature, class basis, class director, class model>
int TACSShellElement<quadrature, basis, director, model>::evalPointQuantity(
    int elemIndex, int quantityType, double time, int n, double pt[],
    const TacsScalar Xpts[], const TacsScalar vars[], const TacsScalar dvars[],
    const TacsScalar ddvars[], TacsScalar *detXd, TacsScalar *quantity) {
  // Compute the node normal directions
  TacsScalar fn[3 * num_nodes];
  TacsShellComputeNodeNormals<basis>(Xpts, fn);

  if (quantityType == TACS_FAILURE_INDEX ||
      quantityType == TACS_STRAIN_ENERGY_DENSITY) {
    if (quantity) {
      // Compute the director rates
      TacsScalar d[dsize], ddot[dsize];
      director::template computeDirectorRates<vars_per_node, offset, num_nodes>(
          vars, dvars, fn, d, ddot);

      // Set the total number of tying points needed for this element
      TacsScalar ety[basis::NUM_TYING_POINTS];
      model::template computeTyingStrain<vars_per_node, basis>(Xpts, fn, vars,
                                                               d, ety);

      // Compute X, X,xi and the interpolated normal n0
      TacsScalar X[3], Xxi[6], n0[3], T[9];
      basis::template interpFields<3, 3>(pt, Xpts, X);
      basis::template interpFieldsGrad<3, 3>(pt, Xpts, Xxi);
      basis::template interpFields<3, 3>(pt, fn, n0);

      // Compute the transformation at the quadrature point
      transform->computeTransform(Xxi, n0, T);

      // Evaluate the displacement gradient at the point
      TacsScalar XdinvT[9], XdinvzT[9];
      TacsScalar u0x[9], u1x[9];
      *detXd = TacsShellComputeDispGrad<vars_per_node, basis>(
          pt, Xpts, vars, fn, d, Xxi, n0, T, XdinvT, XdinvzT, u0x, u1x);

      // Evaluate the tying components of the strain
      TacsScalar gty[6];  // The symmetric components of the tying strain
      basis::interpTyingStrain(pt, ety, gty);

      // Compute the symmetric parts of the tying strain
      TacsScalar e0ty[6];  // e0ty = XdinvT^{T}*gty*XdinvT
      mat3x3SymmTransformTranspose(XdinvT, gty, e0ty);

      // Compute the set of strain components
      TacsScalar e[9];  // The components of the strain
      model::evalStrain(u0x, u1x, e0ty, e);
      e[8] = 0.0;

      if (quantityType == TACS_FAILURE_INDEX) {
        *quantity = con->evalFailure(elemIndex, pt, X, e);
      } else {  // quantityType == TACS_STRAIN_ENERGY_DENSITY
        TacsScalar s[9];
        con->evalStress(elemIndex, pt, X, e, s);
        *quantity = 0.0;
        for (int i = 0; i < 9; i++) {
          *quantity += e[i] * s[i];
        }
      }
    }

    return 1;
  } else if (quantityType == TACS_ELEMENT_DENSITY) {
    if (quantity) {
      TacsScalar Xxi[6], n0[3], X[3];
      basis::template interpFields<3, 3>(pt, Xpts, X);
      basis::template interpFieldsGrad<3, 3>(pt, Xpts, Xxi);
      basis::template interpFields<3, 3>(pt, fn, n0);

      TacsScalar Xd[9];
      TacsShellAssembleFrame(Xxi, n0, Xd);
      *detXd = det3x3(Xd);
      *quantity = con->evalDensity(elemIndex, pt, X);
    }

    return 1;
  } else if (quantityType == TACS_ELEMENT_DISPLACEMENT) {
    if (quantity) {
      TacsScalar Xxi[6], n0[3], X[3];
      basis::template interpFields<3, 3>(pt, Xpts, X);
      basis::template interpFieldsGrad<3, 3>(pt, Xpts, Xxi);
      basis::template interpFields<3, 3>(pt, fn, n0);

      TacsScalar Xd[9];
      TacsShellAssembleFrame(Xxi, n0, Xd);
      *detXd = det3x3(Xd);

      // Compute the interpolated displacements
      basis::template interpFields<vars_per_node, 3>(pt, vars, quantity);
    }

    return 3;
  } else if (quantityType == TACS_ELEMENT_DENSITY_MOMENT) {
    if (quantity) {
      TacsScalar Xxi[6], n0[3], X[3];
      basis::template interpFields<3, 3>(pt, Xpts, X);
      basis::template interpFieldsGrad<3, 3>(pt, Xpts, Xxi);
      basis::template interpFields<3, 3>(pt, fn, n0);

      TacsScalar Xd[9];
      TacsShellAssembleFrame(Xxi, n0, Xd);
      *detXd = det3x3(Xd);
      TacsScalar moments[3];
      con->evalMassMoments(elemIndex, pt, X, moments);
      TacsScalar density = moments[0];

      quantity[0] = density * X[0] + moments[1] * n0[0];
      quantity[1] = density * X[1] + moments[1] * n0[1];
      quantity[2] = density * X[2] + moments[1] * n0[2];
    }

    return 3;
  } else if (quantityType == TACS_ELEMENT_MOMENT_OF_INERTIA) {
    if (quantity) {
      // Compute X, X,xi and the interpolated normal n0
      TacsScalar X[3], Xxi[6], n0[3], T[9];
      basis::template interpFields<3, 3>(pt, Xpts, X);
      basis::template interpFieldsGrad<3, 3>(pt, Xpts, Xxi);
      basis::template interpFields<3, 3>(pt, fn, n0);

      // Compute the transformation at the quadrature point
      transform->computeTransform(Xxi, n0, T);

      TacsScalar Xd[9];
      TacsShellAssembleFrame(Xxi, n0, Xd);
      *detXd = det3x3(Xd);

      TacsScalar I0[6] = {0.0};

      // Evaluate the self MOI
      TacsScalar moments[3];
      con->evalMassMoments(elemIndex, pt, X, moments);
      TacsScalar density = moments[0];
      I0[0] = I0[3] = moments[2] - moments[1] * moments[1] / density;
      // Compute T*I0*T^{T}
      mat3x3SymmTransform(T, I0, quantity);
      TacsScalar dXcg[3];
      for (int i = 0; i < 3; i++) {
        dXcg[i] = X[i] + moments[1] / density * n0[i];
      }

      // Use parallel axis theorem to move MOI to origin
      quantity[0] += density * (dXcg[1] * dXcg[1] + dXcg[2] * dXcg[2]);
      quantity[1] += -density * dXcg[0] * dXcg[1];
      quantity[2] += -density * dXcg[0] * dXcg[2];
      quantity[3] += density * (dXcg[0] * dXcg[0] + dXcg[2] * dXcg[2]);
      quantity[4] += -density * dXcg[2] * dXcg[1];
      quantity[5] += density * (dXcg[0] * dXcg[0] + dXcg[1] * dXcg[1]);
    }

    return 6;
  }

  else if (quantityType == TACS_ELEMENT_ENCLOSED_VOLUME) {
    if (quantity) {
      // Compute X, X,xi and the interpolated normal n0
      TacsScalar Xxi[6], n0[3], X[3];
      basis::template interpFields<3, 3>(pt, Xpts, X);
      basis::template interpFieldsGrad<3, 3>(pt, Xpts, Xxi);
      basis::template interpFields<3, 3>(pt, fn, n0);

      TacsScalar Xd[9];
      TacsShellAssembleFrame(Xxi, n0, Xd);
      *detXd = det3x3(Xd);

      // Compute 1/3*int[x * n]dA
      // This can be shown to equivalent to the volume through Gauss' Theorem
      quantity[0] = (X[0] * n0[0] + X[1] * n0[1] + X[2] * n0[2]) / 3.0;
    }

    return 1;
  }

  return 0;
}

template <class quadrature, class basis, class director, class model>
void TACSShellElement<quadrature, basis, director, model>::
    addPointQuantityDVSens(int elemIndex, int quantityType, double time,
                           TacsScalar scale, int n, double pt[],
                           const TacsScalar Xpts[], const TacsScalar vars[],
                           const TacsScalar dvars[], const TacsScalar ddvars[],
                           const TacsScalar dfdq[], int dvLen,
                           TacsScalar dfdx[]) {
  if (quantityType == TACS_FAILURE_INDEX ||
      quantityType == TACS_STRAIN_ENERGY_DENSITY) {
    // Compute the node normal directions
    TacsScalar fn[3 * num_nodes];
    TacsShellComputeNodeNormals<basis>(Xpts, fn);

    // Compute the director rates
    TacsScalar d[dsize], ddot[dsize];
    director::template computeDirectorRates<vars_per_node, offset, num_nodes>(
        vars, dvars, fn, d, ddot);

    // Set the total number of tying points needed for this element
    TacsScalar ety[basis::NUM_TYING_POINTS];
    model::template computeTyingStrain<vars_per_node, basis>(Xpts, fn, vars, d,
                                                             ety);

    // Compute X, X,xi and the interpolated normal n0
    TacsScalar X[3], Xxi[6], n0[3], T[9];
    basis::template interpFields<3, 3>(pt, Xpts, X);
    basis::template interpFieldsGrad<3, 3>(pt, Xpts, Xxi);
    basis::template interpFields<3, 3>(pt, fn, n0);

    // Compute the transformation at the quadrature point
    transform->computeTransform(Xxi, n0, T);

    // Evaluate the displacement gradient at the point
    TacsScalar XdinvT[9], XdinvzT[9];
    TacsScalar u0x[9], u1x[9];
    TacsShellComputeDispGrad<vars_per_node, basis>(
        pt, Xpts, vars, fn, d, Xxi, n0, T, XdinvT, XdinvzT, u0x, u1x);

    // Evaluate the tying components of the strain
    TacsScalar gty[6];  // The symmetric components of the tying strain
    basis::interpTyingStrain(pt, ety, gty);

    // Compute the symmetric parts of the tying strain
    TacsScalar e0ty[6];  // e0ty = XdinvT^{T}*gty*XdinvT
    mat3x3SymmTransformTranspose(XdinvT, gty, e0ty);

    // Compute the set of strain components
    TacsScalar e[9];  // The components of the strain
    model::evalStrain(u0x, u1x, e0ty, e);
    e[8] = 0.0;

    if (quantityType == TACS_FAILURE_INDEX) {
      con->addFailureDVSens(elemIndex, scale * dfdq[0], pt, X, e, dvLen, dfdx);
    } else {  // quantityType == TACS_STRAIN_ENERGY_DENSITY
      TacsScalar s[9];
      con->evalStress(elemIndex, pt, X, e, s);
      con->addStressDVSens(elemIndex, scale * dfdq[0], pt, X, e, e, dvLen,
                           dfdx);
    }
  } else if (quantityType == TACS_ELEMENT_DENSITY) {
    TacsScalar X[3];
    basis::template interpFields<3, 3>(pt, Xpts, X);

    con->addDensityDVSens(elemIndex, scale * dfdq[0], pt, X, dvLen, dfdx);
  } else if (quantityType == TACS_ELEMENT_DENSITY_MOMENT) {
    // Compute the node normal directions
    TacsScalar fn[3 * num_nodes];
    TacsShellComputeNodeNormals<basis>(Xpts, fn);

    // Compute X and the interpolated normal n0
    TacsScalar X[3], n0[3];
    basis::template interpFields<3, 3>(pt, Xpts, X);
    basis::template interpFields<3, 3>(pt, fn, n0);

    TacsScalar dfdmoments[3] = {0.0};

    for (int i = 0; i < 3; i++) {
      dfdmoments[0] += scale * dfdq[i] * X[i];
      dfdmoments[1] += scale * dfdq[i] * n0[i];
    }

    con->addMassMomentsDVSens(elemIndex, pt, X, dfdmoments, dvLen, dfdx);
  } else if (quantityType == TACS_ELEMENT_MOMENT_OF_INERTIA) {
    // Compute the node normal directions
    TacsScalar fn[3 * num_nodes];
    TacsShellComputeNodeNormals<basis>(Xpts, fn);

    // Compute X, X,xi and the interpolated normal n0
    TacsScalar X[3], Xxi[6], n0[3], T[9];
    basis::template interpFields<3, 3>(pt, Xpts, X);
    basis::template interpFieldsGrad<3, 3>(pt, Xpts, Xxi);
    basis::template interpFields<3, 3>(pt, fn, n0);

    // Compute the transformation at the quadrature point
    transform->computeTransform(Xxi, n0, T);

    TacsScalar Xd[9];
    TacsShellAssembleFrame(Xxi, n0, Xd);

    TacsScalar dfdI0[6] = {0.0};

    // Evaluate the self MOI
    TacsScalar moments[3];
    con->evalMassMoments(elemIndex, pt, X, moments);
    TacsScalar density = moments[0];

    // Evaluate the self MOI
    TacsScalar dfdmoments[3];
    mat3x3SymmTransformSens(T, dfdq, dfdI0);
    dfdmoments[2] = scale * (dfdI0[0] + dfdI0[3]);
    dfdmoments[1] = -scale * 2.0 * moments[1] / density * (dfdI0[0] + dfdI0[3]);
    dfdmoments[0] = scale * moments[1] * moments[1] / density / density *
                    (dfdI0[0] + dfdI0[3]);

    TacsScalar dXcg[3];
    for (int i = 0; i < 3; i++) {
      dXcg[i] = X[i] + moments[1] / density * n0[i];
    }

    // Use parallel axis theorem to move MOI to origin
    dfdmoments[0] +=
        scale * dfdq[0] *
        (dXcg[1] * dXcg[1] + dXcg[2] * dXcg[2] -
         2.0 * moments[1] / density * (dXcg[1] * n0[1] + dXcg[2] * n0[2]));
    dfdmoments[0] -=
        scale * dfdq[1] *
        (dXcg[0] * dXcg[1] -
         moments[1] / density * (dXcg[0] * n0[1] + dXcg[1] * n0[0]));
    dfdmoments[0] -=
        scale * dfdq[2] *
        (dXcg[0] * dXcg[2] -
         moments[1] / density * (dXcg[0] * n0[2] + dXcg[2] * n0[0]));
    dfdmoments[0] +=
        scale * dfdq[3] *
        (dXcg[0] * dXcg[0] + dXcg[2] * dXcg[2] -
         2.0 * moments[1] / density * (dXcg[0] * n0[0] + dXcg[2] * n0[2]));
    dfdmoments[0] -=
        scale * dfdq[4] *
        (dXcg[2] * dXcg[1] -
         moments[1] / density * (dXcg[1] * n0[2] + dXcg[2] * n0[1]));
    dfdmoments[0] +=
        scale * dfdq[5] *
        (dXcg[0] * dXcg[0] + dXcg[1] * dXcg[1] -
         2.0 * moments[1] / density * (dXcg[0] * n0[0] + dXcg[1] * n0[1]));

    dfdmoments[1] +=
        scale * dfdq[0] * 2.0 * (dXcg[1] * n0[1] + dXcg[2] * n0[2]);
    dfdmoments[1] -= scale * dfdq[1] * (dXcg[0] * n0[1] + dXcg[1] * n0[0]);
    dfdmoments[1] -= scale * dfdq[2] * (dXcg[0] * n0[2] + dXcg[2] * n0[0]);
    dfdmoments[1] +=
        scale * dfdq[3] * 2.0 * (dXcg[0] * n0[0] + dXcg[2] * n0[2]);
    dfdmoments[1] -= scale * dfdq[4] * (dXcg[1] * n0[2] + dXcg[2] * n0[1]);
    dfdmoments[1] +=
        scale * dfdq[5] * 2.0 * (dXcg[0] * n0[0] + dXcg[1] * n0[1]);

    con->addMassMomentsDVSens(elemIndex, pt, X, dfdmoments, dvLen, dfdx);
  }
}

template <class quadrature, class basis, class director, class model>
void TACSShellElement<quadrature, basis, director, model>::
    addPointQuantitySVSens(int elemIndex, int quantityType, double time,
                           TacsScalar alpha, TacsScalar beta, TacsScalar gamma,
                           int n, double pt[], const TacsScalar Xpts[],
                           const TacsScalar vars[], const TacsScalar dvars[],
                           const TacsScalar ddvars[], const TacsScalar dfdq[],
                           TacsScalar dfdu[]) {
  if (quantityType == TACS_FAILURE_INDEX ||
      quantityType == TACS_STRAIN_ENERGY_DENSITY) {
    // Derivative of the director field
    TacsScalar dd[dsize];
    memset(dd, 0, 3 * num_nodes * sizeof(TacsScalar));

    // Zero the contributions to the tying strain derivatives
    TacsScalar dety[basis::NUM_TYING_POINTS];
    memset(dety, 0, basis::NUM_TYING_POINTS * sizeof(TacsScalar));

    // Compute the node normal directions
    TacsScalar fn[3 * num_nodes], Xdn[9 * num_nodes];
    TacsShellComputeNodeNormals<basis>(Xpts, fn, Xdn);

    TacsScalar d[dsize], ddot[dsize], dddot[dsize];
    director::template computeDirectorRates<vars_per_node, offset, num_nodes>(
        vars, dvars, ddvars, fn, d, ddot, dddot);

    // Set the total number of tying points needed for this element
    TacsScalar ety[basis::NUM_TYING_POINTS];
    model::template computeTyingStrain<vars_per_node, basis>(Xpts, fn, vars, d,
                                                             ety);

    // Compute X, X,xi and the interpolated normal n0
    TacsScalar X[3], Xxi[6], n0[3], T[9];
    basis::template interpFields<3, 3>(pt, Xpts, X);
    basis::template interpFieldsGrad<3, 3>(pt, Xpts, Xxi);
    basis::template interpFields<3, 3>(pt, fn, n0);

    // Compute the transformation at the quadrature point
    transform->computeTransform(Xxi, n0, T);

    // Evaluate the displacement gradient at the point
    TacsScalar XdinvT[9], XdinvzT[9];
    TacsScalar u0x[9], u1x[9];
    TacsShellComputeDispGrad<vars_per_node, basis>(
        pt, Xpts, vars, fn, d, Xxi, n0, T, XdinvT, XdinvzT, u0x, u1x);

    // Evaluate the tying components of the strain
    TacsScalar gty[6];  // The symmetric components of the tying strain
    basis::interpTyingStrain(pt, ety, gty);

    // Compute the symmetric parts of the tying strain
    TacsScalar e0ty[6];  // e0ty = XdinvT^{T}*gty*XdinvT
    mat3x3SymmTransformTranspose(XdinvT, gty, e0ty);

    // Compute the set of strain components
    TacsScalar e[9];  // The components of the strain
    model::evalStrain(u0x, u1x, e0ty, e);
    e[8] = 0.0;

    TacsScalar sens[9];
    if (quantityType == TACS_FAILURE_INDEX) {
      // Compute the sensitivity of the failure index w.r.t. the strain
      con->evalFailureStrainSens(elemIndex, pt, X, e, sens);
    } else {  // quantityType == TACS_STRAIN_ENERGY_DENSITY
      // Compute the sensitivity of the strain energy density w.r.t. the strain
      con->evalStress(elemIndex, pt, X, e, sens);
      for (int i = 0; i < 9; i++) {
        sens[i] *= 2.0;
      }
    }

    // Compute the derivative of the product of the stress and strain
    // with respect to u0x, u1x and e0ty
    TacsScalar du0x[9], du1x[9], de0ty[6];
    model::evalStrainSens(alpha * dfdq[0], sens, u0x, u1x, du0x, du1x, de0ty);

    // Add the contributions to the residual from du0x, du1x and dCt
    TacsShellAddDispGradSens<vars_per_node, basis>(pt, T, XdinvT, XdinvzT, du0x,
                                                   du1x, dfdu, dd);

    // Compute the of the tying strain w.r.t. derivative w.r.t. the coefficients
    TacsScalar dgty[6];
    mat3x3SymmTransformTransSens(XdinvT, de0ty, dgty);

    // Evaluate the tying strain
    basis::addInterpTyingStrainTranspose(pt, dgty, dety);

    // Set the total number of tying points needed for this element
    model::template addComputeTyingStrainTranspose<vars_per_node, basis>(
        Xpts, fn, vars, d, dety, dfdu, dd);

    // Add the contributions to the director field
    director::template addDirectorResidual<vars_per_node, offset, num_nodes>(
        vars, dvars, ddvars, fn, dd, dfdu);
  } else if (quantityType == TACS_ELEMENT_DISPLACEMENT) {
    // Compute the interpolated displacements
    basis::template addInterpFieldsTranspose<vars_per_node, 3>(pt, dfdq, dfdu);
  }
}

/*
  The largest magnitude of the entries of q
*/
template <class quadrature, class basis, class director, class model>
double TACSShellElement<quadrature, basis, director, model>::getMaxAbs(
    const TacsScalar q[]) {
  double value = 0.0;
  for (int i = 0; i < num_vars; i++) {
    value = fmax(value, fabs(TacsRealPart(q[i])));
  }
  return value;
}

/*
  Write psi^{T}*K*phi or psi^{T}*G*phi as the sum of

  coef[i]*psi^{T}*R(a[i]*vars + b[i]*phi)

  where R is the static residual, with the nonlinear strains for G. With
  TACSLinearizedRotation the strains are at most quadratic in the state, so R
  is a cubic polynomial and these combinations are exact: the scaling only
  balances the size of the terms to limit the round-off. For the linear
  strain models psi^{T}*K*phi = psi^{T}*R(phi).

  Returns the number of terms
*/
template <class quadrature, class basis, class director, class model>
int TACSShellElement<quadrature, basis, director, model>::getMatProductTerms(
    ElementMatrixType matType, const TacsScalar vars[], const TacsScalar phi[],
    double coef[], double a[], double b[]) {
  if (matType == TACS_STIFFNESS_MATRIX && hasLinearStrain()) {
    coef[0] = 1.0;
    a[0] = 0.0;
    b[0] = 1.0;
    return 1;
  }

  double varsNorm = getMaxAbs(vars), phiNorm = getMaxAbs(phi);
  if (phiNorm == 0.0) {
    return 0;
  }

  if (matType == TACS_STIFFNESS_MATRIX) {
    // K*phi = d/dh R(vars + h*phi) at h = 0, from a five-point stencil that
    // is exact for a cubic
    const double steps[4] = {1.0, -1.0, 2.0, -2.0};
    const double weights[4] = {8.0, -8.0, -1.0, 1.0};
    double h = (varsNorm > 0.0 ? varsNorm : 1.0) / phiNorm;
    for (int i = 0; i < 4; i++) {
      coef[i] = weights[i] / (12.0 * h);
      a[i] = 1.0;
      b[i] = steps[i] * h;
    }
    return 4;
  }

  // G is the derivative of the nonlinear tangent stiffness along vars at zero
  // state, so psi^{T}*G*phi is the part of psi^{T}*R that is linear in both
  // vars and phi
  if (varsNorm == 0.0) {
    return 0;
  }
  const double signs[4][2] = {
      {1.0, 1.0}, {1.0, -1.0}, {-1.0, 1.0}, {-1.0, -1.0}};
  for (int i = 0; i < 4; i++) {
    coef[i] = 0.25 * signs[i][0] * signs[i][1] * varsNorm * phiNorm;
    a[i] = signs[i][0] / varsNorm;
    b[i] = signs[i][1] / phiNorm;
  }
  return 4;
}

/*
  Add the derivative of psi^{T}*(matrix)*phi w.r.t. the design variables
*/
template <class quadrature, class basis, class director, class model>
void TACSShellElement<quadrature, basis, director, model>::
    addMatDVSensInnerProduct(ElementMatrixType matType, int elemIndex,
                             double time, TacsScalar scale,
                             const TacsScalar psi[], const TacsScalar phi[],
                             const TacsScalar Xpts[], const TacsScalar vars[],
                             int dvLen, TacsScalar dfdx[]) {
  if (matType == TACS_MASS_MATRIX) {
    const int nquad = quadrature::getNumQuadraturePoints();

    TacsScalar fn[3 * num_nodes];
    TacsShellComputeNodeNormals<basis>(Xpts, fn);

    TacsScalar zeros[num_vars];
    memset(zeros, 0, num_vars * sizeof(TacsScalar));

    // The derivatives of the director field along psi and phi
    TacsScalar d[dsize], ddot[dsize], dddot[dsize];
    TacsScalar dd_psi[dsize], dd_phi[dsize];
    director::template computeDirectorRatesDeriv<vars_per_node, offset,
                                                 num_nodes>(
        vars, zeros, zeros, psi, fn, d, ddot, dddot, dd_psi);
    director::template computeDirectorRatesDeriv<vars_per_node, offset,
                                                 num_nodes>(
        vars, zeros, zeros, phi, fn, d, ddot, dddot, dd_phi);

    for (int quad_index = 0; quad_index < nquad; quad_index++) {
      double pt[3];
      double weight = quadrature::getQuadraturePoint(quad_index, pt);

      // Only detXd is needed from the geometry
      TacsScalar X[3], Xxi[6], n0[3], Xd[9];
      basis::template interpFields<3, 3>(pt, Xpts, X);
      basis::template interpFieldsGrad<3, 3>(pt, Xpts, Xxi);
      basis::template interpFields<3, 3>(pt, fn, n0);
      TacsShellAssembleFrame(Xxi, n0, Xd);
      TacsScalar detXd = weight * det3x3(Xd);

      TacsScalar psi_u0[3], phi_u0[3], psi_d[3], phi_d[3];
      basis::template interpFields<vars_per_node, 3>(pt, psi, psi_u0);
      basis::template interpFields<vars_per_node, 3>(pt, phi, phi_u0);
      basis::template interpFields<3, 3>(pt, dd_psi, psi_d);
      basis::template interpFields<3, 3>(pt, dd_phi, phi_d);

      // psi^{T}*M*phi = int (m0*psi_u.phi_u + m1*(psi_u.phi_d + psi_d.phi_u)
      //                      + m2*psi_d.phi_d) detXd
      TacsScalar coef[3];
      coef[0] = scale * detXd * vec3Dot(psi_u0, phi_u0);
      coef[1] =
          scale * detXd * (vec3Dot(psi_u0, phi_d) + vec3Dot(psi_d, phi_u0));
      coef[2] = scale * detXd * vec3Dot(psi_d, phi_d);

      con->addMassMomentsDVSens(elemIndex, pt, X, coef, dvLen, dfdx);
    }
  } else if (typeid(director) == typeid(TACSLinearizedRotation)) {
    // psi^{T}*K*phi and psi^{T}*G*phi are sums of psi^{T}*R(q) terms, so
    // their derivatives are sums of adjoint-residual products. getMatType
    // treats every type other than the stiffness and mass matrices as the
    // geometric stiffness, which uses the nonlinear strains.
    NonlinearElement nonlinear(transform, con);
    TACSElement *element = this;
    if (matType != TACS_STIFFNESS_MATRIX) {
      element = &nonlinear;
    }

    double coef[4], a[4], b[4];
    int nterms = getMatProductTerms(matType, vars, phi, coef, a, b);
    TacsScalar q[num_vars], zeros[num_vars];
    memset(zeros, 0, num_vars * sizeof(TacsScalar));
    for (int i = 0; i < nterms; i++) {
      for (int j = 0; j < num_vars; j++) {
        q[j] = a[i] * vars[j] + b[i] * phi[j];
      }
      element->addAdjResProduct(elemIndex, time, coef[i] * scale, psi, Xpts, q,
                                zeros, zeros, dvLen, dfdx);
    }
  } else {
    // The residual is not a polynomial of the state for the other directors
    TACSElement::addMatDVSensInnerProduct(matType, elemIndex, time, scale, psi,
                                          phi, Xpts, vars, dvLen, dfdx);
  }
}

/*
  Add the derivative of psi^{T}*(matrix)*phi w.r.t. the node locations
*/
template <class quadrature, class basis, class director, class model>
void TACSShellElement<quadrature, basis, director, model>::
    addMatXptSensInnerProduct(ElementMatrixType matType, int elemIndex,
                              double time, TacsScalar scale,
                              const TacsScalar psi[], const TacsScalar phi[],
                              const TacsScalar Xpts[], const TacsScalar vars[],
                              TacsScalar dfdXpts[]) {
  if (matType == TACS_MASS_MATRIX) {
    // psi^{T}*M*phi depends on the node locations through detXd and through
    // the reference normals that the director derivatives psi_d and phi_d
    // are taken about
    const int nquad = quadrature::getNumQuadraturePoints();

    TacsScalar fn[3 * num_nodes];
    TacsShellComputeNodeNormals<basis>(Xpts, fn);

    TacsScalar zeros[num_vars];
    memset(zeros, 0, num_vars * sizeof(TacsScalar));

    TacsScalar d[dsize], ddot[dsize], dddot[dsize];
    TacsScalar dd_psi[dsize], dd_phi[dsize];
    director::template computeDirectorRatesDeriv<vars_per_node, offset,
                                                 num_nodes>(
        vars, zeros, zeros, psi, fn, d, ddot, dddot, dd_psi);
    director::template computeDirectorRatesDeriv<vars_per_node, offset,
                                                 num_nodes>(
        vars, zeros, zeros, phi, fn, d, ddot, dddot, dd_phi);

    TacsScalar dfn[3 * num_nodes];
    memset(dfn, 0, 3 * num_nodes * sizeof(TacsScalar));

    // The seeds on the director derivatives along psi and phi
    TacsScalar dd_seed_psi[dsize], dd_seed_phi[dsize];
    memset(dd_seed_psi, 0, dsize * sizeof(TacsScalar));
    memset(dd_seed_phi, 0, dsize * sizeof(TacsScalar));

    for (int quad_index = 0; quad_index < nquad; quad_index++) {
      double pt[3];
      double weight = quadrature::getQuadraturePoint(quad_index, pt);

      // Only detXd is needed from the geometry
      TacsScalar X[3], Xxi[6], n0[3], Xd[9];
      basis::template interpFields<3, 3>(pt, Xpts, X);
      basis::template interpFieldsGrad<3, 3>(pt, Xpts, Xxi);
      basis::template interpFields<3, 3>(pt, fn, n0);
      TacsShellAssembleFrame(Xxi, n0, Xd);
      TacsScalar detXd = weight * det3x3(Xd);

      TacsScalar psi_u0[3], phi_u0[3], psi_d[3], phi_d[3];
      basis::template interpFields<vars_per_node, 3>(pt, psi, psi_u0);
      basis::template interpFields<vars_per_node, 3>(pt, phi, phi_u0);
      basis::template interpFields<3, 3>(pt, dd_psi, psi_d);
      basis::template interpFields<3, 3>(pt, dd_phi, phi_d);

      TacsScalar moments[3];
      con->evalMassMoments(elemIndex, pt, X, moments);

      // The seed on detXd
      TacsScalar coefTotal =
          scale *
          (moments[0] * vec3Dot(psi_u0, phi_u0) +
           moments[1] * (vec3Dot(psi_u0, phi_d) + vec3Dot(psi_d, phi_u0)) +
           moments[2] * vec3Dot(psi_d, phi_d));

      TacsScalar dXxi[6], dn0[3];
      TacsShellComputeDetXdSens(coefTotal * weight, Xxi, n0, dXxi, dn0);

      basis::template addInterpFieldsGradTranspose<3, 3>(pt, dXxi, dfdXpts);
      basis::template addInterpFieldsTranspose<3, 3>(pt, dn0, dfn);

      // The seeds on psi_d and phi_d
      TacsScalar dpsi_d[3], dphi_d[3];
      for (int i = 0; i < 3; i++) {
        dpsi_d[i] =
            scale * detXd * (moments[1] * phi_u0[i] + moments[2] * phi_d[i]);
        dphi_d[i] =
            scale * detXd * (moments[1] * psi_u0[i] + moments[2] * psi_d[i]);
      }
      basis::template addInterpFieldsTranspose<3, 3>(pt, dpsi_d, dd_seed_psi);
      basis::template addInterpFieldsTranspose<3, 3>(pt, dphi_d, dd_seed_phi);
    }

    // Add the sensitivity of the director derivatives to the reference
    // normals
    TacsScalar zero_dd[dsize];
    memset(zero_dd, 0, dsize * sizeof(TacsScalar));
    director::template addDirectorRefNormalSens<vars_per_node, offset,
                                                num_nodes>(
        vars, psi, fn, zero_dd, dd_seed_psi, dfn);
    director::template addDirectorRefNormalSens<vars_per_node, offset,
                                                num_nodes>(
        vars, phi, fn, zero_dd, dd_seed_phi, dfn);

    TacsShellAddNodeNormalsSens<basis>(Xpts, dfn, dfdXpts);
  } else if (typeid(director) == typeid(TACSLinearizedRotation)) {
    // See addMatDVSensInnerProduct
    NonlinearElement nonlinear(transform, con);
    TACSElement *element = this;
    if (matType != TACS_STIFFNESS_MATRIX) {
      element = &nonlinear;
    }

    double coef[4], a[4], b[4];
    int nterms = getMatProductTerms(matType, vars, phi, coef, a, b);
    TacsScalar q[num_vars], zeros[num_vars];
    memset(zeros, 0, num_vars * sizeof(TacsScalar));
    for (int i = 0; i < nterms; i++) {
      for (int j = 0; j < num_vars; j++) {
        q[j] = a[i] * vars[j] + b[i] * phi[j];
      }
      element->addAdjResXptProduct(elemIndex, time, coef[i] * scale, psi, Xpts,
                                   q, zeros, zeros, dfdXpts);
    }
  } else {
    TACSElement::addMatXptSensInnerProduct(matType, elemIndex, time, scale, psi,
                                           phi, Xpts, vars, dfdXpts);
  }
}

/*
  Compute the derivative of psi^{T}*(matrix)*phi w.r.t. the state variables
*/
template <class quadrature, class basis, class director, class model>
void TACSShellElement<quadrature, basis, director, model>::
    getMatSVSensInnerProduct(ElementMatrixType matType, int elemIndex,
                             double time, const TacsScalar psi[],
                             const TacsScalar phi[], const TacsScalar Xpts[],
                             const TacsScalar vars[], TacsScalar dfdu[]) {
  if (typeid(director) != typeid(TACSLinearizedRotation)) {
    TACSElement::getMatSVSensInnerProduct(matType, elemIndex, time, psi, phi,
                                          Xpts, vars, dfdu);
    return;
  }

  // With TACSLinearizedRotation the mass matrix does not depend on the state,
  // and neither does the stiffness matrix of the linear strain models
  memset(dfdu, 0, num_vars * sizeof(TacsScalar));
  double psiNorm = getMaxAbs(psi), phiNorm = getMaxAbs(phi);
  if (matType == TACS_MASS_MATRIX || psiNorm == 0.0 || phiNorm == 0.0 ||
      (matType == TACS_STIFFNESS_MATRIX && hasLinearStrain())) {
    return;
  }

  // K is symmetric, so the derivative of psi^{T}*K*phi is the second
  // derivative of the static residual along psi and phi. R is a cubic
  // polynomial of the state, so the four-point combination is exact. G is
  // linear in vars, and its derivative is that of K at vars = 0.
  NonlinearElement nonlinear(transform, con);
  const double base = (matType == TACS_STIFFNESS_MATRIX ? 1.0 : 0.0);
  TacsScalar q[num_vars], res[num_vars], zeros[num_vars];
  memset(zeros, 0, num_vars * sizeof(TacsScalar));
  const double signs[4][2] = {
      {1.0, 1.0}, {1.0, -1.0}, {-1.0, 1.0}, {-1.0, -1.0}};
  for (int i = 0; i < 4; i++) {
    for (int j = 0; j < num_vars; j++) {
      q[j] = base * vars[j] + signs[i][0] / psiNorm * psi[j] +
             signs[i][1] / phiNorm * phi[j];
    }
    memset(res, 0, num_vars * sizeof(TacsScalar));
    nonlinear.addResidual(elemIndex, time, Xpts, q, zeros, zeros, res);
    for (int j = 0; j < num_vars; j++) {
      dfdu[j] += 0.25 * signs[i][0] * signs[i][1] * psiNorm * phiNorm * res[j];
    }
  }
}

/*
  Get the element data for the basis
*/
template <class quadrature, class basis, class director, class model>
void TACSShellElement<quadrature, basis, director, model>::getAverageStresses(
    int elemIndex, ElementType etype, const TacsScalar Xpts[],
    const TacsScalar vars[], const TacsScalar dvars[],
    const TacsScalar ddvars[], TacsScalar *avgStresses) {
  if (etype == TACS_BEAM_OR_SHELL_ELEMENT) {
    // Get the number of nodes associated with the visualization
    int num_vis_nodes = TacsGetNumVisNodes(basis::getLayoutType());

    // Compute the node normal directions
    TacsScalar fn[3 * num_nodes], Xdn[9 * num_nodes];
    TacsShellComputeNodeNormals<basis>(Xpts, fn, Xdn);

    // Store information about the transformation and derivatives at each node
    // for the drilling degrees of freedom
    TacsScalar etn[num_nodes];
    TacsScalar XdinvTn[9 * num_nodes], Tn[9 * num_nodes];
    TacsScalar u0xn[9 * num_nodes], Ctn[csize];
    TacsShellComputeDrillStrain<vars_per_node, offset, basis, director, model>(
        transform, Xdn, fn, vars, XdinvTn, Tn, u0xn, Ctn, etn);

    TacsScalar d[dsize], ddot[dsize], dddot[dsize];
    director::template computeDirectorRates<vars_per_node, offset, num_nodes>(
        vars, dvars, ddvars, fn, d, ddot, dddot);

    // Set the total number of tying points needed for this element
    TacsScalar ety[basis::NUM_TYING_POINTS];
    model::template computeTyingStrain<vars_per_node, basis>(Xpts, fn, vars, d,
                                                             ety);

    TacsScalar loc_avgStresses[9];
    // memset(loc_avgStresses,0,9);
    for (int i = 0; i < 9; i++) {
      loc_avgStresses[i] = 0.0;
    }

    // Loop over each quadrature point and add the residual contribution
    for (int index = 0; index < num_vis_nodes; index++) {
      // Get the quadrature weight
      double pt[3];
      basis::getNodePoint(index, pt);

      // Compute X, X,xi and the interpolated normal n0
      TacsScalar X[3], Xxi[6], n0[3], T[9], et;
      basis::template interpFields<3, 3>(pt, Xpts, X);
      basis::template interpFieldsGrad<3, 3>(pt, Xpts, Xxi);
      basis::template interpFields<3, 3>(pt, fn, n0);
      basis::template interpFields<1, 1>(pt, etn, &et);

      // Compute the transformation at the quadrature point
      transform->computeTransform(Xxi, n0, T);

      // Evaluate the displacement gradient at the point
      TacsScalar XdinvT[9], XdinvzT[9];
      TacsScalar u0x[9], u1x[9];
      TacsShellComputeDispGrad<vars_per_node, basis>(
          pt, Xpts, vars, fn, d, Xxi, n0, T, XdinvT, XdinvzT, u0x, u1x);

      // Evaluate the tying components of the strain
      TacsScalar gty[6];  // The symmetric components of the tying strain
      basis::interpTyingStrain(pt, ety, gty);

      // Compute the symmetric parts of the tying strain
      TacsScalar e0ty[6];  // e0ty = XdinvT^{T}*gty*XdinvT
      mat3x3SymmTransformTranspose(XdinvT, gty, e0ty);

      // Compute the set of strain components
      TacsScalar e[9];  // The components of the strain
      model::evalStrain(u0x, u1x, e0ty, e);
      e[8] = et;

      // Compute the corresponding stresses
      TacsScalar s[9];
      con->evalStress(elemIndex, pt, X, e, s);

      for (int i = 0; i < 9; i++) {
        loc_avgStresses[i] += s[i];
      }
    }

    // average the average stresses among the quadrature points
    for (int i = 0; i < 9; i++) {
      loc_avgStresses[i] /= num_vis_nodes;
      avgStresses[i] += loc_avgStresses[i];
    }
  }
}

/*
  Get the element data for the basis
*/
template <class quadrature, class basis, class director, class model>
void TACSShellElement<quadrature, basis, director, model>::getOutputData(
    int elemIndex, ElementType etype, int write_flag, const TacsScalar Xpts[],
    const TacsScalar vars[], const TacsScalar dvars[],
    const TacsScalar ddvars[], int ld_data, TacsScalar *data) {
  if (etype == TACS_BEAM_OR_SHELL_ELEMENT) {
    // Get the number of nodes associated with the visualization
    int num_vis_nodes = TacsGetNumVisNodes(basis::getLayoutType());

    // Compute the node normal directions
    TacsScalar fn[3 * num_nodes], Xdn[9 * num_nodes];
    TacsShellComputeNodeNormals<basis>(Xpts, fn, Xdn);

    // Store information about the transformation and derivatives at each node
    // for the drilling degrees of freedom
    TacsScalar etn[num_nodes];
    TacsScalar XdinvTn[9 * num_nodes], Tn[9 * num_nodes];
    TacsScalar u0xn[9 * num_nodes], Ctn[csize];
    TacsShellComputeDrillStrain<vars_per_node, offset, basis, director, model>(
        transform, Xdn, fn, vars, XdinvTn, Tn, u0xn, Ctn, etn);

    TacsScalar d[dsize], ddot[dsize], dddot[dsize];
    director::template computeDirectorRates<vars_per_node, offset, num_nodes>(
        vars, dvars, ddvars, fn, d, ddot, dddot);

    // Set the total number of tying points needed for this element
    TacsScalar ety[basis::NUM_TYING_POINTS];
    model::template computeTyingStrain<vars_per_node, basis>(Xpts, fn, vars, d,
                                                             ety);

    // Loop over each quadrature point and add the residual contribution
    for (int index = 0; index < num_vis_nodes; index++) {
      // Get the quadrature weight
      double pt[3];
      basis::getNodePoint(index, pt);

      // Compute X, X,xi and the interpolated normal n0
      TacsScalar X[3], Xxi[6], n0[3], T[9], et;
      basis::template interpFields<3, 3>(pt, Xpts, X);
      basis::template interpFieldsGrad<3, 3>(pt, Xpts, Xxi);
      basis::template interpFields<3, 3>(pt, fn, n0);
      basis::template interpFields<1, 1>(pt, etn, &et);

      // Compute the transformation at the quadrature point
      transform->computeTransform(Xxi, n0, T);

      // Evaluate the displacement gradient at the point
      TacsScalar XdinvT[9], XdinvzT[9];
      TacsScalar u0x[9], u1x[9];
      TacsShellComputeDispGrad<vars_per_node, basis>(
          pt, Xpts, vars, fn, d, Xxi, n0, T, XdinvT, XdinvzT, u0x, u1x);

      // Evaluate the tying components of the strain
      TacsScalar gty[6];  // The symmetric components of the tying strain
      basis::interpTyingStrain(pt, ety, gty);

      // Compute the symmetric parts of the tying strain
      TacsScalar e0ty[6];  // e0ty = XdinvT^{T}*gty*XdinvT
      mat3x3SymmTransformTranspose(XdinvT, gty, e0ty);

      // Compute the set of strain components
      TacsScalar e[9];  // The components of the strain
      model::evalStrain(u0x, u1x, e0ty, e);
      e[8] = et;

      // Compute the corresponding stresses
      TacsScalar s[9];
      con->evalStress(elemIndex, pt, X, e, s);

      if (write_flag & TACS_OUTPUT_NODES) {
        data[0] = X[0];
        data[1] = X[1];
        data[2] = X[2];
        data += 3;
      }
      if (write_flag & TACS_OUTPUT_DISPLACEMENTS) {
        int len = vars_per_node;
        if (len > 6) {
          len = 6;
        }
        for (int i = 0; i < len; i++) {
          data[i] = vars[i + vars_per_node * index];
        }
        for (int i = len; i < 6; i++) {
          data[i] = 0.0;
        }
        data += 6;
      }
      if (write_flag & TACS_OUTPUT_STRAINS) {
        for (int i = 0; i < 9; i++) {
          data[i] = e[i];
        }
        data += 9;
      }
      if (write_flag & TACS_OUTPUT_STRESSES) {
        for (int i = 0; i < 9; i++) {
          data[i] = s[i];
        }
        data += 9;
      }
      if (write_flag & TACS_OUTPUT_EXTRAS) {
        for (int failInd = 0; failInd < 7; failInd++) {
          data[failInd] =
              con->evalFailureFieldValue(elemIndex, pt, X, e, failInd);
        }
        for (int dvInd = 0; dvInd < 7; dvInd++) {
          data[dvInd + 7] = con->evalDesignFieldValue(elemIndex, pt, X, dvInd);
        }
        data += 14;
      }
      if (write_flag & TACS_OUTPUT_COORDINATE_FRAME) {
        data[0] = T[0];
        data[1] = T[3];
        data[2] = T[6];

        data[3] = T[1];
        data[4] = T[4];
        data[5] = T[7];

        data[6] = T[2];
        data[7] = T[5];
        data[8] = T[8];
        data += 9;
      }
    }
  }
}

template <int vars_per_node, class basis, class model>
int TacsTestShellTyingStrain(double dh = 1e-7, int test_print_level = 2,
                             double test_fail_atol = 1e-5,
                             double test_fail_rtol = 1e-5) {
  const int size = vars_per_node * basis::NUM_NODES;
  const int usize = 3 * basis::NUM_NODES;
  const int dsize = 3 * basis::NUM_NODES;

  TacsScalar Xpts[3 * basis::NUM_NODES], fn[3 * basis::NUM_NODES];
  TacsGenerateRandomArray(Xpts, 3 * basis::NUM_NODES);
  TacsGenerateRandomArray(fn, 3 * basis::NUM_NODES);

  TacsScalar d[dsize], vars[size];
  TacsGenerateRandomArray(d, dsize);
  TacsGenerateRandomArray(vars, size);

  TacsScalar XdinvT[9];
  TacsGenerateRandomArray(XdinvT, 9);

  TacsScalar de0ty[6], d2e0ty[36];
  TacsGenerateRandomArray(de0ty, 6);
  TacsGenerateRandomArray(d2e0ty, 36);

  double pt[2];
  TacsGenerateRandomArray(pt, 2);

  TacsScalar dety[basis::NUM_TYING_POINTS];
  TacsScalar d2ety[basis::NUM_TYING_POINTS * basis::NUM_TYING_POINTS];
  TacsScalar d2etyu[basis::NUM_TYING_POINTS * usize];
  TacsScalar d2etyd[basis::NUM_TYING_POINTS * dsize];
  memset(dety, 0, basis::NUM_TYING_POINTS * sizeof(TacsScalar));
  memset(
      d2ety, 0,
      basis::NUM_TYING_POINTS * basis::NUM_TYING_POINTS * sizeof(TacsScalar));
  memset(d2etyu, 0, basis::NUM_TYING_POINTS * usize * sizeof(TacsScalar));
  memset(d2etyd, 0, basis::NUM_TYING_POINTS * dsize * sizeof(TacsScalar));

  TacsScalar ety[basis::NUM_TYING_POINTS];
  model::template computeTyingStrain<vars_per_node, basis>(Xpts, fn, vars, d,
                                                           ety);

  // Evaluate the tying components of the strain
  TacsScalar gty[6];  // The symmetric components of the tying strain
  basis::interpTyingStrain(pt, ety, gty);

  // Compute the symmetric parts of the tying strain
  TacsScalar e0ty[6];  // e0ty = XdinvT^{T}*gty*XdinvT
  mat3x3SymmTransformTranspose(XdinvT, gty, e0ty);

  // Compute the of the tying strain w.r.t. derivative w.r.t. the coefficients
  TacsScalar dgty[6], d2gty[36];
  mat3x3SymmTransformTransSens(XdinvT, de0ty, dgty);
  mat3x3SymmTransformTransHessian(XdinvT, d2e0ty, d2gty);

  // Evaluate the tying strain
  basis::addInterpTyingStrainTranspose(pt, dgty, dety);
  basis::addInterpTyingStrainHessian(pt, d2gty, d2ety);

  TacsScalar res[size], dd[dsize];
  memset(res, 0, size * sizeof(TacsScalar));
  memset(dd, 0, dsize * sizeof(TacsScalar));

  TacsScalar mat[size * size], d2d[dsize * dsize], d2du[dsize * usize];
  memset(mat, 0, size * size * sizeof(TacsScalar));
  memset(d2d, 0, dsize * dsize * sizeof(TacsScalar));
  memset(d2du, 0, dsize * usize * sizeof(TacsScalar));

  // Set the total number of tying points needed for this element
  model::template addComputeTyingStrainTranspose<vars_per_node, basis>(
      Xpts, fn, vars, d, dety, res, dd);
  model::template addComputeTyingStrainHessian<vars_per_node, basis>(
      1.0, Xpts, fn, vars, d, dety, d2ety, d2etyu, d2etyd, mat, d2d, d2du);

  TacsScalar fdmat[size * size], fdd2du[dsize * usize];
  for (int i = 0; i < size; i++) {
    TacsScalar varst[size];
    memcpy(varst, vars, size * sizeof(TacsScalar));

#ifdef TACS_USE_COMPLEX
    varst[i] = vars[i] + TacsScalar(0.0, dh);
#else
    varst[i] = vars[i] + dh;
#endif  // TACS_USE_COMPLEX

    // Perturb the variables
    TacsScalar etyt[basis::NUM_TYING_POINTS];
    model::template computeTyingStrain<vars_per_node, basis>(Xpts, fn, varst, d,
                                                             etyt);

    // Evaluate the tying components of the strain
    TacsScalar gtyt[6];  // The symmetric components of the tying strain
    basis::interpTyingStrain(pt, etyt, gtyt);

    // Compute the symmetric parts of the tying strain
    TacsScalar e0tyt[6];
    mat3x3SymmTransformTranspose(XdinvT, gtyt, e0tyt);

    TacsScalar de0tyt[6];
    for (int j = 0; j < 6; j++) {
      de0tyt[j] = de0ty[j];
      for (int k = 0; k < 6; k++) {
        de0tyt[j] += d2e0ty[6 * j + k] * (e0tyt[k] - e0ty[k]);
      }
    }

    // Compute the of the tying strain w.r.t. derivative w.r.t. the coefficients
    TacsScalar dgtyt[6];
    mat3x3SymmTransformTransSens(XdinvT, de0tyt, dgtyt);

    TacsScalar detyt[basis::NUM_TYING_POINTS];
    memset(detyt, 0, basis::NUM_TYING_POINTS * sizeof(TacsScalar));

    // Evaluate the tying strain
    basis::addInterpTyingStrainTranspose(pt, dgtyt, detyt);

    TacsScalar rest[size], ddt[dsize];
    memset(rest, 0, size * sizeof(TacsScalar));
    memset(ddt, 0, dsize * sizeof(TacsScalar));

    // Set the total number of tying points needed for this element
    model::template addComputeTyingStrainTranspose<vars_per_node, basis>(
        Xpts, fn, varst, d, detyt, rest, ddt);

    for (int j = 0; j < size; j++) {
#ifdef TACS_USE_COMPLEX
      fdmat[size * j + i] = TacsImagPart(rest[j]) / dh;
#else
      fdmat[size * j + i] = (rest[j] - res[j]) / dh;
#endif  // TACS_USE_COMPLEX
    }

    if (i % vars_per_node < 3) {
      int index = 3 * (i / vars_per_node) + i % vars_per_node;
      for (int j = 0; j < dsize; j++) {
#ifdef TACS_USE_COMPLEX
        fdd2du[usize * j + index] = TacsImagPart(ddt[j]) / dh;
#else
        fdd2du[usize * j + index] = (ddt[j] - dd[j]) / dh;
#endif  // TACS_USE_COMPLEX
      }
    }
  }

  int fail = 0;
  double max_err, max_rel;
  int max_err_index, max_rel_index;

  // Compute the error
  max_err = TacsGetMaxError(mat, fdmat, size * size, &max_err_index);
  max_rel = TacsGetMaxRelError(mat, fdmat, size * size, &max_rel_index);

  if (test_print_level > 0) {
    fprintf(stderr, "Testing the second derivative w.r.t. vars\n");
    fprintf(stderr, "Max Err: %10.4e in component %d.\n", max_err,
            max_err_index);
    fprintf(stderr, "Max REr: %10.4e in component %d.\n", max_rel,
            max_rel_index);
  }
  // Print the error if required
  if (test_print_level > 1) {
    TacsPrintErrorComponents(stderr, "mat", mat, fdmat, size * size);
  }
  if (test_print_level) {
    fprintf(stderr, "\n");
  }

  fail = (max_err > test_fail_atol || max_rel > test_fail_rtol);

  // Compute the error
  max_err = TacsGetMaxError(d2du, fdd2du, dsize * usize, &max_err_index);
  max_rel = TacsGetMaxRelError(d2du, fdd2du, dsize * usize, &max_rel_index);

  if (test_print_level > 0) {
    fprintf(stderr, "Testing the second derivative w.r.t. vars and d\n");
    fprintf(stderr, "Max Err: %10.4e in component %d.\n", max_err,
            max_err_index);
    fprintf(stderr, "Max REr: %10.4e in component %d.\n", max_rel,
            max_rel_index);
  }
  // Print the error if required
  if (test_print_level > 1) {
    TacsPrintErrorComponents(stderr, "d2du", d2du, fdd2du, dsize * usize);
  }
  if (test_print_level) {
    fprintf(stderr, "\n");
  }

  fail = (max_err > test_fail_atol || max_rel > test_fail_rtol);

  TacsScalar fdd2d[dsize * dsize];
  for (int i = 0; i < dsize; i++) {
    TacsScalar dt[size];
    memcpy(dt, d, dsize * sizeof(TacsScalar));

#ifdef TACS_USE_COMPLEX
    dt[i] = d[i] + TacsScalar(0.0, dh);
#else
    dt[i] = d[i] + dh;
#endif  // TACS_USE_COMPLEX

    // Perturb the variables
    TacsScalar etyt[basis::NUM_TYING_POINTS];
    model::template computeTyingStrain<vars_per_node, basis>(Xpts, fn, vars, dt,
                                                             etyt);

    // Evaluate the tying components of the strain
    TacsScalar gtyt[6];  // The symmetric components of the tying strain
    basis::interpTyingStrain(pt, etyt, gtyt);

    // Compute the symmetric parts of the tying strain
    TacsScalar e0tyt[6];
    mat3x3SymmTransformTranspose(XdinvT, gtyt, e0tyt);

    TacsScalar de0tyt[6];
    for (int j = 0; j < 6; j++) {
      de0tyt[j] = de0ty[j];
      for (int k = 0; k < 6; k++) {
        de0tyt[j] += d2e0ty[6 * j + k] * (e0tyt[k] - e0ty[k]);
      }
    }

    // Compute the of the tying strain w.r.t. derivative w.r.t. the coefficients
    TacsScalar dgtyt[6];
    mat3x3SymmTransformTransSens(XdinvT, de0tyt, dgtyt);

    TacsScalar detyt[basis::NUM_TYING_POINTS];
    memset(detyt, 0, basis::NUM_TYING_POINTS * sizeof(TacsScalar));

    // Evaluate the tying strain
    basis::addInterpTyingStrainTranspose(pt, dgtyt, detyt);

    TacsScalar rest[size], ddt[dsize];
    memset(rest, 0, size * sizeof(TacsScalar));
    memset(ddt, 0, dsize * sizeof(TacsScalar));

    // Set the total number of tying points needed for this element
    model::template addComputeTyingStrainTranspose<vars_per_node, basis>(
        Xpts, fn, vars, dt, detyt, rest, ddt);

    for (int j = 0; j < dsize; j++) {
#ifdef TACS_USE_COMPLEX
      fdd2d[dsize * j + i] = TacsImagPart(ddt[j]) / dh;
#else
      fdd2d[dsize * j + i] = (ddt[j] - dd[j]) / dh;
#endif  // TACS_USE_COMPLEX
    }
  }

  // Compute the error
  max_err = TacsGetMaxError(d2d, fdd2d, dsize * dsize, &max_err_index);
  max_rel = TacsGetMaxRelError(d2d, fdd2d, dsize * dsize, &max_rel_index);

  if (test_print_level > 0) {
    fprintf(stderr, "Testing the second derivative w.r.t. d\n");
    fprintf(stderr, "Max Err: %10.4e in component %d.\n", max_err,
            max_err_index);
    fprintf(stderr, "Max REr: %10.4e in component %d.\n", max_rel,
            max_rel_index);
  }
  // Print the error if required
  if (test_print_level > 1) {
    TacsPrintErrorComponents(stderr, "d2d", d2d, fdd2d, dsize * dsize);
  }
  if (test_print_level) {
    fprintf(stderr, "\n");
  }

  fail = (max_err > test_fail_atol || max_rel > test_fail_rtol);

  return fail;
}

#endif  // TACS_SHELL_ELEMENT_H