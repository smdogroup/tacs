#ifndef TACS_BEAM_TRACTION_H
#define TACS_BEAM_TRACTION_H

#include <algorithm>

#include "TACSA2DUtilities.h"
#include "TACSBeamConstitutive.h"
#include "TACSBeamElementBasis.h"
#include "TACSBeamElementQuadrature.h"
#include "TACSBeamUtilities.h"
#include "TACSElement.h"
#include "TACSElementAlgebra.h"
#include "TACSElementTypes.h"
#include "TACSGaussQuadrature.h"

template <int vars_per_node, class quadrature, class basis>
class TACSBeamTraction : public TACSElement {
 public:
  TACSBeamTraction(const TacsScalar _t[], int useConstTrac = 1,
                   const int *_tDVNums = NULL) {
    // Traction is constant across element
    if (useConstTrac) {
      for (int i = 0; i < basis::NUM_NODES; i++) {
        for (int j = 0; j < 3; j++) {
          t[3 * i + j] = _t[j];
        }
      }
    }
    // Traction varies across element
    else {
      for (int i = 0; i < 3 * basis::NUM_NODES; i++) {
        t[i] = _t[i];
      }
    }
    if (_tDVNums) {
      std::copy_n(_tDVNums, 3, tDVNums);
    } else {
      tDVNums[0] = tDVNums[1] = tDVNums[2] = -1;
    }
  }

  const char *getObjectName() { return "TACSBeamTraction"; }

  int getVarsPerNode() { return vars_per_node; }
  int getNumNodes() { return basis::NUM_NODES; }

  ElementLayout getLayoutType() { return basis::getLayoutType(); }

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
    int num = 0;
    for (int i = 0; i < 3; i++) {
      if (tDVNums[i] >= 0) {
        if (dvNums && num < dvLen) {
          dvNums[num] = tDVNums[i];
        }
        num++;
      }
    }
    return num;
  }

  int setDesignVars(int elemIndex, int dvLen, const TacsScalar dvs[]) {
    int num = 0;
    for (int i = 0; i < 3; i++) {
      if (tDVNums[i] >= 0) {
        if (num < dvLen) {
          TacsScalar tval = dvs[num];
          for (int j = 0; j < basis::NUM_NODES; j++) {
            t[3 * j + i] = tval;
          }
        }
        num++;
      }
    }
    return num;
  }

  int getDesignVars(int elemIndex, int dvLen, TacsScalar dvs[]) {
    int num = 0;
    for (int i = 0; i < 3; i++) {
      if (tDVNums[i] >= 0) {
        if (dvs && num < dvLen) {
          dvs[num] = t[i];
        }
        num++;
      }
    }
    return num;
  }

  int getDesignVarRange(int elemIndex, int dvLen, TacsScalar lb[],
                        TacsScalar ub[]) {
    int num = 0;
    for (int i = 0; i < 3; i++) {
      if (tDVNums[i] >= 0) {
        if (num < dvLen) {
          lb[num] = -TACS_LARGE_DV_BOUND;
          ub[num] = TACS_LARGE_DV_BOUND;
        }
        num++;
      }
    }
    return num;
  }

  void addResidual(int elemIndex, double time, const TacsScalar *Xpts,
                   const TacsScalar *vars, const TacsScalar *dvars,
                   const TacsScalar *ddvars, TacsScalar *res) {
    // Compute the number of quadrature points
    const int nquad = quadrature::getNumQuadraturePoints();

    // Loop over each quadrature point and add the residual contribution
    for (int quad_index = 0; quad_index < nquad; quad_index++) {
      // Get the quadrature weight
      double pt[3];
      double weight = quadrature::getQuadraturePoint(quad_index, pt);

      // Tangent to the beam
      A2D::Vec<TacsScalar, 3> X0xi;

      // Compute X, X,xi and the interpolated normal
      basis::template interpFieldsGrad<3, 3>(pt, Xpts, A2D::get_data(X0xi));

      // Compute the determinant of the transform
      TacsScalar detXd;
      A2D::VecNorm(X0xi, detXd);

      // Compute the traction
      TacsScalar tr[3];
      basis::template interpFields<3, 3>(pt, t, tr);
      tr[0] *= -detXd * weight;
      tr[1] *= -detXd * weight;
      tr[2] *= -detXd * weight;

      basis::template addInterpFieldsTranspose<vars_per_node, 3>(pt, tr, res);
    }
  }

 private:
  TacsScalar t[3 * basis::NUM_NODES];
  int tDVNums[3];
};

#endif  // TACS_BEAM_TRACTION_H
