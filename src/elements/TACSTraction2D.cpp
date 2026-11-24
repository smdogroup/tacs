/*
  This file is part of TACS: The Toolkit for the Analysis of Composite
  Structures, a parallel finite-element code for structural and
  multidisciplinary design optimization.

  Copyright (C) 2014 Georgia Tech Research Corporation

  TACS is licensed under the Apache License, Version 2.0 (the
  "License"); you may not use this software except in compliance with
  the License.  You may obtain a copy of the License at

  http://www.apache.org/licenses/LICENSE-2.0
*/

#include "TACSTraction2D.h"

#include <algorithm>

#include "TACSElementAlgebra.h"

TACSTraction2D::TACSTraction2D(int _varsPerNode, int _faceIndex,
                               TACSElementBasis *_basis,
                               const TacsScalar _trac[],
                               int _tractionCoordinateComponent,
                               const int *_tracDVNums) {
  varsPerNode = _varsPerNode;
  faceIndex = _faceIndex;
  basis = _basis;
  basis->incref();
  tractionCoordinateComponent = _tractionCoordinateComponent;
  getTractionComponents = NULL;
  if (tractionCoordinateComponent) {
    std::copy_n(_trac, varsPerNode, trac);
  } else {
    std::copy_n(_trac, 2 * varsPerNode, trac);
  }
  initTracDVNums(_tracDVNums);

  // The design variables set one traction value per variable. That only
  // matches the storage of trac when the tractions are coordinate components.
  // With tractionCoordinateComponent == 0, trac holds a direction vector for
  // each variable, so design variables are not supported.
  if (!tractionCoordinateComponent) {
    int hasDVs = 0;
    for (int i = 0; i < varsPerNode; i++) {
      if (tracDVNums[i] >= 0) {
        hasDVs = 1;
        tracDVNums[i] = -1;
      }
    }
    if (hasDVs) {
      fprintf(stderr,
              "TACSTraction2D: Traction design variables are only supported "
              "when tractionCoordinateComponent is non-zero. The traction "
              "design variable numbers are ignored\n");
    }
  }
}

TACSTraction2D::TACSTraction2D(
    int _varsPerNode, int _faceIndex, TACSElementBasis *_basis,
    void (*_getTractionComponents)(int, int, double, const TacsScalar *,
                                   const TacsScalar *, TacsScalar *)) {
  varsPerNode = _varsPerNode;
  faceIndex = _faceIndex;
  basis = _basis;
  basis->incref();
  tractionCoordinateComponent = 0;
  getTractionComponents = _getTractionComponents;
  initTracDVNums(NULL);
}

void TACSTraction2D::initTracDVNums(const int *_tracDVNums) {
  if (_tracDVNums) {
    std::copy_n(_tracDVNums, varsPerNode, tracDVNums);
  } else {
    for (int i = 0; i < varsPerNode; i++) {
      tracDVNums[i] = -1;
    }
  }
}

TACSTraction2D::~TACSTraction2D() { basis->decref(); }

const char *TACSTraction2D::getObjectName() { return "TACSTraction2D"; }

// Get the layout properties of the element
int TACSTraction2D::getVarsPerNode() { return varsPerNode; }

int TACSTraction2D::getNumNodes() { return basis->getNumNodes(); }

ElementLayout TACSTraction2D::getLayoutType() { return basis->getLayoutType(); }

TACSElementBasis *TACSTraction2D::getElementBasis() { return basis; }

int TACSTraction2D::getNumQuadraturePoints() {
  return basis->getNumQuadraturePoints();
}

double TACSTraction2D::getQuadratureWeight(int n) {
  return basis->getQuadratureWeight(n);
}

double TACSTraction2D::getQuadraturePoint(int n, double pt[]) {
  return basis->getQuadraturePoint(n, pt);
}

int TACSTraction2D::getNumElementFaces() { return basis->getNumElementFaces(); }

int TACSTraction2D::getNumFaceQuadraturePoints(int face) {
  return basis->getNumFaceQuadraturePoints(face);
}

double TACSTraction2D::getFaceQuadraturePoint(int face, int n, double pt[],
                                              double tangent[]) {
  return basis->getFaceQuadraturePoint(face, n, pt, tangent);
}

int TACSTraction2D::getDesignVarNums(int elemIndex, int dvLen, int dvNums[]) {
  int num = 0;
  for (int i = 0; i < varsPerNode; i++) {
    if (tracDVNums[i] >= 0) {
      if (dvNums && num < dvLen) {
        dvNums[num] = tracDVNums[i];
      }
      num++;
    }
  }
  return num;
}

int TACSTraction2D::setDesignVars(int elemIndex, int dvLen,
                                  const TacsScalar dvs[]) {
  int num = 0;
  for (int i = 0; i < varsPerNode; i++) {
    if (tracDVNums[i] >= 0) {
      if (num < dvLen) {
        trac[i] = dvs[num];
      }
      num++;
    }
  }
  return num;
}

int TACSTraction2D::getDesignVars(int elemIndex, int dvLen, TacsScalar dvs[]) {
  int num = 0;
  for (int i = 0; i < varsPerNode; i++) {
    if (tracDVNums[i] >= 0) {
      if (dvs && num < dvLen) {
        dvs[num] = trac[i];
      }
      num++;
    }
  }
  return num;
}

int TACSTraction2D::getDesignVarRange(int elemIndex, int dvLen, TacsScalar lb[],
                                      TacsScalar ub[]) {
  int num = 0;
  for (int i = 0; i < varsPerNode; i++) {
    if (tracDVNums[i] >= 0) {
      if (num < dvLen) {
        lb[num] = -TACS_LARGE_DV_BOUND;
        ub[num] = TACS_LARGE_DV_BOUND;
      }
      num++;
    }
  }
  return num;
}

/*
  Add the residual to the provided vector
*/
void TACSTraction2D::addResidual(int elemIndex, double time,
                                 const TacsScalar *Xpts, const TacsScalar *vars,
                                 const TacsScalar *dvars,
                                 const TacsScalar *ddvars, TacsScalar *res) {
  // Compute the number of quadrature points
  const int nquad = basis->getNumFaceQuadraturePoints(faceIndex);

  // Loop over each quadrature point and add the residual contribution
  for (int n = 0; n < nquad; n++) {
    // Get the quadrature weight
    double pt[3], tangent[6];
    double weight = basis->getFaceQuadraturePoint(faceIndex, n, pt, tangent);

    // Get the face normal
    TacsScalar X[3], Xd[6], normal[3];
    TacsScalar area = basis->getFaceNormal(faceIndex, n, Xpts, X, Xd, normal);

    // Compute the inverse of the transformation
    TacsScalar J[4];
    inv2x2(Xd, J);

    // Multiply the weight by the quadrature point
    area *= weight;

    // Evaluate the weak form of the model
    TacsScalar DUt[3 * TACSElement2D::MAX_VARS_PER_NODE];
    TacsScalar DUx[2 * TACSElement2D::MAX_VARS_PER_NODE];
    memset(DUt, 0, 3 * varsPerNode * sizeof(TacsScalar));
    memset(DUx, 0, 2 * varsPerNode * sizeof(TacsScalar));

    if (getTractionComponents) {
      getTractionComponents(elemIndex, time, faceIndex, X, normal, trac);

      // Set the coefficients for the traction
      for (int k = 0; k < varsPerNode; k++) {
        DUt[3 * k] = -trac[k];
      }
    } else if (tractionCoordinateComponent) {
      for (int k = 0; k < varsPerNode; k++) {
        DUt[3 * k] = -trac[k];
      }
    } else {
      for (int k = 0; k < varsPerNode; k++) {
        DUt[3 * k] = -vec2Dot(&trac[2 * k], normal);
      }
    }

    // Add the weak form of the residual at this point
    basis->addWeakResidual(n, pt, area, J, varsPerNode, DUt, DUx, res);
  }
}

/*
  Add the residual and Jacobians to the arrays
*/
void TACSTraction2D::addJacobian(int elemIndex, double time, TacsScalar alpha,
                                 TacsScalar beta, TacsScalar gamma,
                                 const TacsScalar *Xpts, const TacsScalar *vars,
                                 const TacsScalar *dvars,
                                 const TacsScalar *ddvars, TacsScalar *res,
                                 TacsScalar *mat) {
  // Compute the number of quadrature points
  const int nquad = basis->getNumFaceQuadraturePoints(faceIndex);

  // Loop over each quadrature point and add the residual contribution
  for (int n = 0; n < nquad; n++) {
    // Get the quadrature weight
    double pt[3], tangent[6];
    double weight = basis->getFaceQuadraturePoint(faceIndex, n, pt, tangent);

    // Get the face normal
    TacsScalar X[3], Xd[6], normal[3];
    TacsScalar area = basis->getFaceNormal(faceIndex, n, Xpts, X, Xd, normal);

    // Compute the inverse of the transformation
    TacsScalar J[4];
    inv2x2(Xd, J);

    // Multiply the weight by the quadrature point
    area *= weight;

    // Evaluate the weak form of the model
    TacsScalar DUt[3 * TACSElement2D::MAX_VARS_PER_NODE];
    TacsScalar DUx[2 * TACSElement2D::MAX_VARS_PER_NODE];
    memset(DUt, 0, 3 * varsPerNode * sizeof(TacsScalar));
    memset(DUx, 0, 2 * varsPerNode * sizeof(TacsScalar));

    if (getTractionComponents) {
      getTractionComponents(elemIndex, time, faceIndex, X, normal, trac);

      // Set the coefficients for the traction
      for (int k = 0; k < varsPerNode; k++) {
        DUt[3 * k] = -trac[k];
      }
    } else if (tractionCoordinateComponent) {
      for (int k = 0; k < varsPerNode; k++) {
        DUt[3 * k] = -trac[k];
      }
    } else {
      for (int k = 0; k < varsPerNode; k++) {
        DUt[3 * k] = -vec2Dot(&trac[2 * k], normal);
      }
    }

    // Add the weak form of the residual at this point
    if (res) {
      basis->addWeakResidual(n, pt, area, J, varsPerNode, DUt, DUx, res);
    }
  }
}
