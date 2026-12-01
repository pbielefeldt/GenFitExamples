#ifndef GFCYLINDRICAL_EXAMPLE_RESIDUALS_H
#define GFCYLINDRICAL_EXAMPLE_RESIDUALS_H

// Residual and pull of a fitted track with respect to the Monte-Carlo truth,
// measured at the track's read-out plane (see GFCylindricalExample.cpp).
//
// Decisions and reasoning:
//  - The residual is evaluated at the per-track read-out plane (perpendicular
//    to the fitted track at its POCA to the Z axis), not per hit. Both the
//    fitted state and the truth state are extrapolated ONTO that plane with
//    rep->extrapolateToPlane — note that extrapolateToLine would leave the
//    state on a different plane (spanned by dir x z and z, containing the Z
//    axis), so the read-out plane is built explicitly and used for both.
//  - In GenFit's 5D plane state (q/p, u', v', u, v) the plane coordinates
//    are entries 3 and 4, with variances cov(3,3) and cov(4,4). The residual
//    is fitted minus truth in u and v; this works for straight tracks and
//    helices alike.
//  - Expectation: both residual distributions are centered at 0 and not
//    skewed, because the hit smearing is symmetric Gaussian noise and the
//    fit is unbiased.
//  - Residuals alone do not validate the fit: their width says nothing about
//    whether the fitted covariance is correct. The standard check is the
//    pull = residual / sigma_fit, where sigma_fit is the fitted uncertainty
//    in the same plane coordinate; pulls should be centered at 0 with width 1.

#include <cmath>

#include <DetPlane.h>
#include <MeasuredStateOnPlane.h>
#include <StateOnPlane.h>
#include <TVector3.h>
#include <TVectorD.h>

// A 2D residual in the read-out plane, in cm.
struct PlaneResidual {
  double u; // along the plane's U axis
  double v; // along the plane's V axis
};

// Compute the residual of the fitted track with respect to the truth at the
// read-out plane. fittedState and truthState are extrapolated onto the plane
// here (fittedState keeps its propagated covariance). Returns fitted minus
// truth in the plane's u/v coordinates.
inline PlaneResidual residualAtPlane(
    genfit::MeasuredStateOnPlane& fittedState,
    const genfit::SharedPlanePtr& plane,
    genfit::StateOnPlane& truthState,
    const genfit::AbsTrackRep* fitRep,
    const genfit::AbsTrackRep* truthRep) {
  fitRep->extrapolateToPlane(fittedState, plane);
  truthRep->extrapolateToPlane(truthState, plane);

  // Fitted plane coordinates: entries 3 (u) and 4 (v) of the 5D state.
  const TVectorD& fstate = fittedState.getState();
  // Truth plane coordinates: project (truth position - plane origin) on U/V.
  const TVector3 truthPos = truthRep->getPos(truthState);
  const TVector3 rel = truthPos - plane->getO();
  return PlaneResidual{fstate[3] - rel.Dot(plane->getU()),
                       fstate[4] - rel.Dot(plane->getV())};
}

// Pulls at the read-out plane: residual divided by the fitted uncertainty in
// the same plane coordinate (entries 3/4 of the 5D covariance). Needs the
// full MeasuredStateOnPlane — slicing it to a StateOnPlane would throw the
// covariance away.
inline double pullU(const genfit::MeasuredStateOnPlane& fittedState, double resU) {
  return resU / std::sqrt(fittedState.getCov()(3, 3));
}
inline double pullV(const genfit::MeasuredStateOnPlane& fittedState, double resV) {
  return resV / std::sqrt(fittedState.getCov()(4, 4));
}

#endif // GFCYLINDRICAL_EXAMPLE_RESIDUALS_H
