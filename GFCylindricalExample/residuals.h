#ifndef GFCYLINDRICAL_EXAMPLE_RESIDUALS_H
#define GFCYLINDRICAL_EXAMPLE_RESIDUALS_H

// Residual and pull of a fitted track with respect to the Monte-Carlo truth,
// measured at the track's read-out plane (see GFCylindricalExample.cpp).
//
// Decisions and reasoning:
//  - The residual is evaluated at the per-track read-out plane (perpendicular
//    to the fitted track at its POCA to the Z axis), not per hit. The plane is
//    2D, so the residual vector (fitted position minus truth intersection with
//    the plane) is projected onto the plane's U and V axes, giving two 1D
//    residuals per track.
//  - Expectation: both residual distributions are centered at 0 and not
//    skewed, because the hit smearing is symmetric Gaussian noise and the fit
//    is unbiased.
//  - Residuals alone do not validate the fit: their width says nothing about
//    whether the fitted covariance is correct. The standard check is the
//    pull = residual / sigma_fit, where sigma_fit is the fitted position
//    uncertainty projected onto the same plane axis; pulls should be centered
//    at 0 with width 1.

#include <cmath>

#include <DetPlane.h>
#include <MeasuredStateOnPlane.h>
#include <StateOnPlane.h>
#include <TMatrixDSym.h>
#include <TVector3.h>

#include "tracks.h"

// A 2D residual in the read-out plane, in cm.
struct PlaneResidual {
  double u; // along the plane's U axis
  double v; // along the plane's V axis
};

// Compute the residual of the fitted state at the read-out plane with respect
// to the truth track: intersect the (straight) truth line with the plane and
// project the difference to the fitted position onto the U/V axes.
inline PlaneResidual residualAtPlane(const genfit::StateOnPlane& fittedState,
                                     const genfit::SharedPlanePtr& plane,
                                     const McTrack& truth,
                                     const genfit::AbsTrackRep* rep) {
  const TVector3 fittedPos = rep->getPos(fittedState);

  // Intersection of the truth line (origin o, direction d) with the plane
  // (point p0, normal n): s = (p0 - o).n / (d.n), point = o + s*d.
  const TVector3 o(truth.origin.x, truth.origin.y, truth.origin.z);
  const TVector3 d(truth.direction.x, truth.direction.y, truth.direction.z);
  const TVector3 n = plane->getNormal();
  const double s = (plane->getO() - o).Dot(n) / d.Dot(n); // d.n ~ 1 here
  const TVector3 truthPos = o + s * d;

  const TVector3 r = fittedPos - truthPos;
  return PlaneResidual{r.Dot(plane->getU()), r.Dot(plane->getV())};
}

// Pull of the fitted state at the read-out plane: residual divided by the
// fitted position uncertainty projected onto the given plane axis.
// Needs the full MeasuredStateOnPlane (with covariance) — slicing it to a
// StateOnPlane would throw the covariance away.
inline double pullAtPlane(const genfit::MeasuredStateOnPlane& fittedState,
                          const genfit::SharedPlanePtr& plane,
                          const TVector3& axis, double residual,
                          const genfit::AbsTrackRep* rep) {
  // 6D covariance (x,y,z,px,py,pz) of the fitted state; the position block is
  // the top-left 3x3. Project it onto the axis: var = axis^T C_pos axis.
  const TMatrixDSym cov6 = rep->get6DCov(fittedState);
  double var = 0.0;
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) var += axis[i] * cov6(i, j) * axis[j];
  return residual / std::sqrt(var);
}

#endif // GFCYLINDRICAL_EXAMPLE_RESIDUALS_H
