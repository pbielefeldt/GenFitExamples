#ifndef GFCYLINDRICAL_EXAMPLE_VERTEX_H
#define GFCYLINDRICAL_EXAMPLE_VERTEX_H

// Vertex fit for one event (a set of fitted tracks from a common vertex).
//
// NOTE: GFRave (GenFit's wrapper around the rave library) is the intended
// vertex fitter, but the docker.io/pbielefeldt/genfit:02-03-00-2 image does
// NOT ship GFRave (no rave library). As a stand-in we use a simple analytic
// vertex fit: the vertex is the least-squares common point of the tracks,
// weighted by each track's position covariance at its read-out plane. With
// B = 0 the tracks are straight lines and this is exact; with B != 0 it is a
// linearized approximation around each track's POCA (the helix is locally a
// straight line there). Swap in GFRave once the image provides it.
//
// Unified definition (see docs/readout-plane.md): everything is anchored to
// the Z (beam) axis. Each track contributes its POCA-to-Z point and its
// read-out plane (perpendicular to the fitted track); the vertex is fitted
// from those. For a single track the vertex degenerates to the track's POCA.

#include <vector>

#include <TMatrixD.h>
#include <TMatrixDSym.h>
#include <TVectorD.h>
#include <TVector3.h>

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
    cov2inv.Invert(&det2);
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

#endif // GFCYLINDRICAL_EXAMPLE_VERTEX_H
