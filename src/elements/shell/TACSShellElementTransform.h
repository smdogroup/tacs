#ifndef TACS_SHELL_ELEMENT_TRANSFORM_H
#define TACS_SHELL_ELEMENT_TRANSFORM_H

#include "TACSElementAlgebra.h"
#include "TACSObject.h"

/*
  Compute the transformation from the local coordinates
  to
*/
class TACSShellTransform : public TACSObject {
 public:
  /*
    Given the local shell element reference frame Xf, compute the
    transformation from the global coordinates to the shell-aligned local axis.
  */
  virtual void computeTransform(const TacsScalar Xxi[], const TacsScalar n0[],
                                TacsScalar T[]) = 0;

  /*
    Given the forward inputs Xxi/n0 (as passed to computeTransform) and an
    upstream seed dT on the transform T, accumulate the sensitivity of T
    with respect to Xxi and n0 into dXxi/dn0 (accumulate, not overwrite).
  */
  virtual void addTransformSens(const TacsScalar Xxi[], const TacsScalar n0[],
                                const TacsScalar dT[], TacsScalar dXxi[],
                                TacsScalar dn0[]) = 0;

 protected:
  /*
    Adjoint of T = [t1 | n x t1 | n], where n = n0/|n0| and t1 is the
    normalized projection of a onto the plane perpendicular to n. Given the
    seed dT, adds the sensitivities w.r.t. a and n0 into da and dn0.
  */
  static void addProjectedTransformSens(const TacsScalar a[],
                                        const TacsScalar n0[],
                                        const TacsScalar dT[], TacsScalar da[],
                                        TacsScalar dn0[]) {
    TacsScalar n[3] = {n0[0], n0[1], n0[2]};
    TacsScalar ninv = 1.0 / sqrt(vec3Dot(n, n));
    vec3Scale(ninv, n);

    TacsScalar d = vec3Dot(n, a);
    TacsScalar t1[3] = {a[0], a[1], a[2]};
    vec3Axpy(-d, n, t1);
    TacsScalar tinv = 1.0 / sqrt(vec3Dot(t1, t1));
    vec3Scale(tinv, t1);

    TacsScalar dt1[3] = {dT[0], dT[3], dT[6]};
    TacsScalar dt2[3] = {dT[1], dT[4], dT[7]};
    TacsScalar dn[3] = {dT[2], dT[5], dT[8]};

    // t2 = n x t1
    crossProductAdd(1.0, t1, dt2, dn);
    crossProductAdd(1.0, dt2, n, dt1);

    // Normalization of the projected vector
    vec3Axpy(-vec3Dot(t1, dt1), t1, dt1);
    vec3Scale(tinv, dt1);

    // Projection a - d*n, with d = n^{T}*a
    TacsScalar dd = -vec3Dot(n, dt1);
    vec3Axpy(-d, dt1, dn);
    vec3Axpy(dd, a, dn);
    vec3Axpy(1.0, dt1, da);
    vec3Axpy(dd, n, da);

    // n = n0/|n0|
    vec3Axpy(-vec3Dot(n, dn), n, dn);
    vec3Axpy(ninv, dn, dn0);
  }
};

class TACSShellNaturalTransform : public TACSShellTransform {
 public:
  TACSShellNaturalTransform() {}

  void computeTransform(const TacsScalar Xxi[], const TacsScalar n0[],
                        TacsScalar T[]) {
    TacsScalar n[3];
    n[0] = n0[0];
    n[1] = n0[1];
    n[2] = n0[2];

    // Scale by the normal
    TacsScalar inv = 1.0 / sqrt(vec3Dot(n, n));
    vec3Scale(inv, n);

    TacsScalar t1[3];
    t1[0] = Xxi[0];
    t1[1] = Xxi[2];
    t1[2] = Xxi[4];

    TacsScalar d = vec3Dot(n, t1);
    vec3Axpy(-d, n, t1);

    inv = 1.0 / sqrt(vec3Dot(t1, t1));
    vec3Scale(inv, t1);

    TacsScalar t2[3];
    crossProduct(n, t1, t2);

    /*

    // Compute the transformation
    TacsScalar t1[3], t2[3];
    t1[0] = Xxi[0];
    t1[1] = Xxi[2];
    t1[2] = Xxi[4];

    t2[0] = Xxi[1];
    t2[1] = Xxi[3];
    t2[2] = Xxi[5];

    // Compute the normal direction
    TacsScalar n[3];
    crossProduct(t1, t2, n);

    // Normalize the normal direction
    TacsScalar invNorm = 1.0/sqrt(vec3Dot(n, n));
    vec3Scale(invNorm, n);

    // Normalize the 1-direction of the element
    TacsScalar inv = 1.0/sqrt(vec3Dot(t1, t1));
    vec3Scale(inv, t1);

    // Take the cross product to determine the 2-direction
    crossProduct(n, t1, t2);
    */

    // Set the components of the transformation
    T[0] = t1[0];
    T[3] = t1[1];
    T[6] = t1[2];

    T[1] = t2[0];
    T[4] = t2[1];
    T[7] = t2[2];

    T[2] = n[0];
    T[5] = n[1];
    T[8] = n[2];
  }

  /*
    Adjoint of computeTransform() above: given the forward inputs Xxi/n0 and
    an upstream seed dT on T, accumulate dXxi/dn0.
  */
  void addTransformSens(const TacsScalar Xxi[], const TacsScalar n0[],
                        const TacsScalar dT[], TacsScalar dXxi[],
                        TacsScalar dn0[]) {
    TacsScalar a[3] = {Xxi[0], Xxi[2], Xxi[4]};
    TacsScalar da[3] = {0.0, 0.0, 0.0};
    addProjectedTransformSens(a, n0, dT, da, dn0);
    dXxi[0] += da[0];
    dXxi[2] += da[1];
    dXxi[4] += da[2];
  }
};

class TACSShellRefAxisTransform : public TACSShellTransform {
 public:
  TACSShellRefAxisTransform(const TacsScalar _axis[]) {
    axis[0] = _axis[0];
    axis[1] = _axis[1];
    axis[2] = _axis[2];

    TacsScalar norm = sqrt(vec3Dot(axis, axis));
    TacsScalar invNorm = 0.0;
    if (norm != 0.0) {
      invNorm = 1.0 / norm;
    }
    vec3Scale(invNorm, axis);
  }

  void getRefAxis(TacsScalar _axis[]) {
    _axis[0] = axis[0];
    _axis[1] = axis[1];
    _axis[2] = axis[2];
  }

  void computeTransform(const TacsScalar Xxi[], const TacsScalar n0[],
                        TacsScalar T[]) {
    TacsScalar n[3];
    n[0] = n0[0];
    n[1] = n0[1];
    n[2] = n0[2];

    // Scale by the normal
    TacsScalar inv = 1.0 / sqrt(vec3Dot(n, n));
    vec3Scale(inv, n);

    // Compute the dot product with
    TacsScalar an = vec3Dot(axis, n);

    // Check if ref axis is parallel with normal
    if (abs(TacsRealPart(an)) > 1.0 - SMALL_NUM) {
      fprintf(stderr,
              "TACSShellRefAxisTransform: Error, user-provided reference axis "
              "is perpendicular to shell. "
              "Element behavior may be ill-conditioned.\n");
    }

    // Take the component of the reference axis perpendicular
    // to the surface
    TacsScalar t1[3];
    t1[0] = axis[0] - an * n[0];
    t1[1] = axis[1] - an * n[1];
    t1[2] = axis[2] - an * n[2];

    // Normalize the new direction
    inv = 1.0 / sqrt(vec3Dot(t1, t1));
    vec3Scale(inv, t1);

    // Take the cross product to determine the 2-direction
    TacsScalar t2[3];
    crossProduct(n, t1, t2);

    /*
        // Compute the transformation
        TacsScalar t1[3], t2[3];
        t1[0] = Xxi[0];
        t1[1] = Xxi[2];
        t1[2] = Xxi[4];

        t2[0] = Xxi[1];
        t2[1] = Xxi[3];
        t2[2] = Xxi[5];
    */

    /*
    // Compute the transformation
    TacsScalar t1[3], t2[3];
    t1[0] = Xxi[0];
    t1[1] = Xxi[2];
    t1[2] = Xxi[4];

    t2[0] = Xxi[1];
    t2[1] = Xxi[3];
    t2[2] = Xxi[5];

    // Compute the normal direction
    TacsScalar n[3];
    crossProduct(t1, t2, n);

    // Normalize the normal direction
    TacsScalar invNorm = 1.0/sqrt(vec3Dot(n, n));
    vec3Scale(invNorm, n);

    // Compute the dot product with
    TacsScalar an = vec3Dot(axis, n);

    // Take the component of the reference axis perpendicular
    // to the surface
    t1[0] = axis[0] - an*n[0];
    t1[1] = axis[1] - an*n[1];
    t1[2] = axis[2] - an*n[2];

    // Normalize the new direction
    TacsScalar inv = 1.0/sqrt(vec3Dot(t1, t1));
    vec3Scale(inv, t1);

    // Take the cross product to determine the 2-direction
    crossProduct(n, t1, t2);
    */

    // Set the components of the transformation
    T[0] = t1[0];
    T[3] = t1[1];
    T[6] = t1[2];

    T[1] = t2[0];
    T[4] = t2[1];
    T[7] = t2[2];

    T[2] = n[0];
    T[5] = n[1];
    T[8] = n[2];
  }

  /*
    Adjoint of computeTransform() above: given the forward inputs Xxi/n0 and
    an upstream seed dT on T, accumulate dXxi/dn0. The in-plane direction
    comes from the reference axis rather than Xxi, so nothing is added to
    dXxi.
  */
  void addTransformSens(const TacsScalar Xxi[], const TacsScalar n0[],
                        const TacsScalar dT[], TacsScalar dXxi[],
                        TacsScalar dn0[]) {
    // The axis is constant, so its sensitivity is discarded
    TacsScalar daxis[3] = {0.0, 0.0, 0.0};
    addProjectedTransformSens(axis, n0, dT, daxis, dn0);
  }

 private:
  TacsScalar axis[3];
  /* Tolerance for colinearity test in between shell normal and ref axis */
  const double SMALL_NUM = 1e-8;
};

#endif  // TACS_SHELL_ELEMENT_TRANSFORM_H