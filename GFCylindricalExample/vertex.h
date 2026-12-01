#ifndef GFCYLINDRICAL_EXAMPLE_VERTEX_H
#define GFCYLINDRICAL_EXAMPLE_VERTEX_H

// Vertex fit for one event (a set of fitted tracks from a common vertex).
//
// NOTE: GFRave (GenFit's wrapper around the rave library) is the intended
// vertex fitter, but the docker.io/pbielefeldt/genfit:02-03-00-2 image does
// NOT ship GFRave (no rave library). As a stand-in we use an iterative
// least-squares fit: fitVertexSimple computes the weighted common point of
// the tracks from per-track constraints (point, plane perpendicular to the
// track, position covariance); fitVertexIterative then re-anchors each
// fitted track at the current vertex estimate (extrapolateToPoint) and
// repeats. The iteration is what makes the fit correct in a magnetic field,
// where the true vertex can be far from a track's POCA to the Z axis and the
// helix deviates from a straight line there. Swap in GFRave once the image
// provides it.
//
// Unified definition (see docs/readout-plane.md): the initial constraints
// are anchored to the Z (beam) axis (POCA to Z + plane perpendicular to the
// fitted track); the iterations re-anchor at the vertex estimate itself. For
// a single track the vertex degenerates to the track's POCA (rank-2
// covariance, zero variance along the track) — callers should treat that as
// "no vertex", not as a vertex fit.

#include <memory>
#include <vector>

#include <DetPlane.h>
#include <Exception.h>
#include <MeasuredStateOnPlane.h>
#include <TMatrixD.h>
#include <TMatrixDSym.h>
#include <TVectorD.h>
#include <TVector3.h>
#include <Track.h>

// Result of a vertex fit: position and 3x3 covariance.
struct VertexFitResult {
  TVector3 position;
  TMatrixDSym cov;
  bool valid;
};

// Least-squares common point of the tracks, using each track's read-out
// plane. Per track i with point p_i on its read-out plane, plane axes u_i/v_i
// (unit vectors in the plane, perpendicular to the track) and 3x3 position
// covariance C_i, the 2D measurement is that the vertex's projection onto
// the plane equals p_i:
//   y_i = (u_i.p_i, v_i.p_i),  J_i = [u_i^T; v_i^T]  (2x3),  cov2_i = J_i C_i J_i^T
// The along-track direction carries no vertex information and is excluded by
// construction (avoiding the ill-conditioned inversion of the full 3x3 C_i,
// whose along-track variance is huge). Normal equations:
//   A = sum J_i^T cov2_i^-1 J_i,  b = sum J_i^T cov2_i^-1 y_i,  v = A^-1 b
// The vertex covariance is A^-1. For a single track A is singular, so the
// vertex degenerates to that track's POCA with its covariance.
inline VertexFitResult fitVertexSimple(const std::vector<TVector3>& points,
                                       const std::vector<TVector3>& planeU,
                                       const std::vector<TVector3>& planeV,
                                       const std::vector<TMatrixDSym>& covs) {
  VertexFitResult result{TVector3(0., 0., 0.), TMatrixDSym(3), false};
  const std::size_t n = points.size();
  if (n == 0) return result;

  if (n == 1) { // degenerate vertex: the track's POCA itself
    result.position = points[0];
    result.cov = covs[0];
    result.valid = true;
    return result;
  }

  TMatrixD A(3, 3); // normal matrix
  TVectorD b(3);   // right-hand side
  for (std::size_t i = 0; i < n; ++i) {
    const TVector3& p = points[i];
    const TVector3& u = planeU[i];
    const TVector3& v = planeV[i];

    // J = [u^T; v^T] (2x3); the in-plane 2x2 covariance is cov2 = J C J^T,
    // computed with ROOT's Similarity (TMatrixDSym::Similarity(n) = n*C*n^T).
    TMatrixD J(2, 3);
    for (int c = 0; c < 3; ++c) {
      J(0, c) = u[c];
      J(1, c) = v[c];
    }
    TMatrixDSym cov2 = covs[i];
    cov2.Similarity(J); // now 2x2: J C J^T
    double det2 = 0.0;
    TMatrixDSym cov2inv = cov2;
    cov2inv.Invert(&det2); // invert the symmetric 2x2
    if (det2 == 0.0) return result;

    // A += J^T cov2^-1 J  and  b += J^T cov2^-1 y,  y = (u.p, v.p)
    const TMatrixD Jt(TMatrixD::kTransposed, J);
    A += Jt * cov2inv * J;
    TVectorD y(2);
    y[0] = u.Dot(p);
    y[1] = v.Dot(p);
    b += Jt * (cov2inv * y);
  }

  TMatrixD cov = A;
  double det = 0.0;
  cov.Invert(&det);
  if (det == 0.0) return result; // singular -> invalid
  TVectorD v = cov * b;
  for (int r = 0; r < 3; ++r) result.position[r] = v[r];
  for (int r = 0; r < 3; ++r)
    for (int c = 0; c < 3; ++c) result.cov(r, c) = cov(r, c);
  result.valid = true;
  return result;
}

// Iterative vertex fit. The one-shot fitVertexSimple anchors each track at
// its POCA to the Z axis; with a magnetic field the true vertex can be many
// cm away from that POCA, where the helix's deviation from a straight line
// is no longer negligible. The usual fix: iterate — extrapolate each fitted
// track to the current vertex estimate (extrapolateToPoint), take the point,
// the plane perpendicular to the track there, and the position covariance,
// and fit again. 2-3 iterations converge.
//
// fittedTracks, pts0/us0/vs0/covs0 must be aligned: entry k is the fitted
// track k and its initial (POCA-based) read-out plane data. If an
// extrapolation throws for a track, its previous constraint is kept.
inline VertexFitResult fitVertexIterative(
    std::vector<std::unique_ptr<genfit::Track>>& fittedTracks,
    const std::vector<TVector3>& pts0,
    const std::vector<TVector3>& us0,
    const std::vector<TVector3>& vs0,
    const std::vector<TMatrixDSym>& covs0) {
  constexpr int kVertexIterations = 3;
  VertexFitResult vtx = fitVertexSimple(pts0, us0, vs0, covs0);
  for (int iter = 0; iter < kVertexIterations; ++iter) {
    if (!vtx.valid || fittedTracks.size() < 2) break;

    std::vector<TVector3> pts, us, vs;
    std::vector<TMatrixDSym> covs;
    for (std::size_t k = 0; k < fittedTracks.size(); ++k) {
      genfit::AbsTrackRep* rep = fittedTracks[k]->getTrackRep(0);
      try {
        genfit::MeasuredStateOnPlane st = fittedTracks[k]->getFittedState();
        rep->extrapolateToPoint(st, vtx.position); // POCA to the current vertex estimate
        const TVector3 pos = rep->getPos(st);
        const TVector3 dir = rep->getDir(st);
        // read-out plane at that point: perpendicular to the track there
        // (built explicitly — the plane extrapolateToPoint leaves the state
        // on is not necessarily this one)
        const genfit::SharedPlanePtr plane(new genfit::DetPlane(pos, dir));
        const TMatrixDSym cov6 = rep->get6DCov(st);
        TMatrixDSym cov3(3);
        for (int r = 0; r < 3; ++r)
          for (int c = 0; c < 3; ++c) cov3(r, c) = cov6(r, c);
        pts.push_back(pos);
        us.push_back(plane->getU());
        vs.push_back(plane->getV());
        covs.push_back(cov3);
      } catch (genfit::Exception&) {
        // keep the previous (POCA-based) constraint for this track
        pts.push_back(pts0[k]);
        us.push_back(us0[k]);
        vs.push_back(vs0[k]);
        covs.push_back(covs0[k]);
      }
    }
    const VertexFitResult vtx2 = fitVertexSimple(pts, us, vs, covs);
    if (!vtx2.valid) break;
    vtx = vtx2;
  }
  return vtx;
}

#endif // GFCYLINDRICAL_EXAMPLE_VERTEX_H
