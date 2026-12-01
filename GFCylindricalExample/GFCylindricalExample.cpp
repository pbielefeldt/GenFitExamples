// GFCylindricalExample
//
// Events with tracks emerging from a cylindrical target (aligned with the Z
// axis):
//  - one shared vertex per event, uniform inside the cylinder volume,
//  - directions uniform in 4*pi (isotropic), random charge and momentum,
//  - each event has a random number of tracks (50% 1, 30% 2, 15% 3, 5% 4).
// Accepted simplifications (see tracks.h): no beam geometry, no weakening of
// the beam through the target, no material effects of the target.
//
// The true trajectory of each track is obtained by propagating the truth
// with GenFit's own Runge-Kutta propagator (straight line for B = 0, helix
// for B != 0 — see genfit_tracks.h), and the hits are placed on that
// trajectory. Each track is then fitted to its (smeared) hits with a Kalman
// fitter, seeded from the hits only. A per-track read-out plane is defined
// at the fitted POCA to the Z axis, the residual/pull with respect to the
// truth is histogrammed there, and a per-event vertex fit (vertex.h) is
// compared to the true vertex.

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <random>
#include <string>
#include <vector>

#include <ConstField.h>
#include <DetPlane.h>
#include <Exception.h>
#include <FieldManager.h>
#include <MaterialEffects.h>
#include <MeasuredStateOnPlane.h>
#include <RKTrackRep.h>
#include <StateOnPlane.h>
#include <TCanvas.h>
#include <TGeoManager.h>
#include <TGeoMaterial.h>
#include <TGeoMaterialInterface.h>
#include <TGeoMedium.h>
#include <TGeoVolume.h>
#include <TH1D.h>
#include <TMatrixDSym.h>
#include <TROOT.h>
#include <TVector3.h>

#include "cylindrical_geometry.h"
#include "fit_tracks.h"
#include "genfit_tracks.h"
#include "hits.h"
#include "plot_tracks.h"
#include "residuals.h"
#include "tracks.h"
#include "vertex.h"

// Run settings.
// Number of events to generate. 2000 (10x the earlier 200) so that the
// residual/pull histograms have enough statistics to tell whether the means
// are consistent with 0 at the ~1/sqrt(N) level (residual centered at 0 and
// not skewed, pull width 1).
constexpr int kNumEvents = 2000;
// Magnetic field along Z, in kGauss — GenFit's AbsBField interface works in
// kGauss (10 kGauss = 1 Tesla). Default 0: tracks stay straight lines and
// the hits carry no information on q/p, so the fitted momentum is then only
// constrained by the seed prior and must not be read as physics. Set
// non-zero (e.g. 15.0 for 1.5 T) to test the effect of a field: the truth
// becomes a helix, the seed a three-point helix fit, and q/p becomes
// measurable from the curvature.
constexpr double kBFieldZKGauss = 0.0;

// Does the (possibly curved) trajectory of a GenFit state cross the finite
// cylinder? Step the state in both directions from its current point and
// check whether any sampled point lies inside the finite cylinder. Used for
// B != 0, where no analytic line-cylinder intersection exists.
inline bool helixCrossesCylinder(const genfit::AbsTrackRep* rep,
                                  const genfit::StateOnPlane& state,
                                  double maxPath) {
  for (const double step : {0.5, -0.5}) {
    genfit::StateOnPlane s = state; // work on a copy
    try {
      for (double d = 0.0; d <= maxPath; d += 0.5) {
        if (d > 0.0) rep->extrapolateBy(s, step);
        const TVector3 p = rep->getPos(s);
        const double r = std::hypot(p.X(), p.Y());
        if (r <= kCylinderRadius + 1e-6 &&
            std::abs(p.Z()) <= kCylinderHalfLength + 1e-6) {
          return true;
        }
      }
    } catch (genfit::Exception&) {
      // ignore failed direction, try the other one
    }
  }
  return false;
}

// Forward exit of a truth track from the finite cylinder for B != 0, found
// by stepping the truth state (coarse 0.5 cm steps — only used for the
// sanity check and the lateral/end-cap count, not for precision).
inline CylinderExit truthExitFromHelix(const McTrack& t, double maxPath = 500.0) {
  genfit::Track truthTrack = makeTruthGenFitTrack(t);
  genfit::AbsTrackRep* rep = truthTrack.getTrackRep(0);
  genfit::StateOnPlane state(rep);
  seedStateAt(rep, state, TVector3(t.origin.x, t.origin.y, t.origin.z),
              TVector3(t.direction.x * t.momMag, t.direction.y * t.momMag,
                       t.direction.z * t.momMag));

  CylinderExit exit{{0.0, 0.0, 0.0}, -1.0, false};
  try {
    for (double d = 0.0; d <= maxPath; d += 0.5) {
      if (d > 0.0) rep->extrapolateBy(state, 0.5);
      const TVector3 p = rep->getPos(state);
      const double r = std::hypot(p.X(), p.Y());
      if (r > kCylinderRadius + 1e-6 || std::abs(p.Z()) > kCylinderHalfLength + 1e-6) {
        exit.pathLength = d;
        exit.throughEndCap =
            std::abs(p.Z()) > kCylinderHalfLength + 1e-6 && r <= kCylinderRadius + 1e-6;
        exit.point = McPoint3D{p.X(), p.Y(), p.Z()};
        break;
      }
    }
  } catch (genfit::Exception&) {
    // no exit found
  }
  return exit;
}

// Result of processing one Monte-Carlo track: truth, hits, trajectory, fit.
struct TrackResult {
  McTrack truth;
  std::vector<McHit> hits;
  std::vector<McPoint3D> trajectory;
  bool truthOk = true;        // truth sanity checks passed
  bool fitConverged = false;  // Kalman fit converged
  bool hasReadoutPlane = false; // fitted state could be extrapolated to the POCA
  bool crossesCylinder = true;  // fitted central trajectory crosses the finite cylinder
  bool seedCrossCheckSkipped = false; // seed line misses the cylinder (B = 0 cross-check)
  bool seedCrossCheckFailed = false;  // GenFit disagreed/threw in the exit cross-check
  bool residualException = false;     // residualAtPlane threw (track excluded)
  double truthExitPath = -1.0;  // forward exit path length of the truth, cm
  bool truthExitEndCap = false; // truth exits through a flat end (not lateral)
  double pVal = 0.0;
  double chi2 = 0.0;
  int ndf = 0;
  double resU = 0.0, resV = 0.0;   // residual at the read-out plane, cm
  double pullU = 0.0, pullV = 0.0; // residual / sigma_fit
  // Vertex-fit input at the read-out plane (only if hasReadoutPlane):
  TVector3 point, axisU, axisV;
  TMatrixDSym cov3;
};

// Generate the hits for one truth track, fit them with GenFit, and evaluate
// the read-out plane residual/pull and the cylinder-crossing check. If
// fittedTrackOut is given and the fit converged with a read-out plane, the
// fitted genfit::Track is moved into it (needed for the iterative vertex
// fit, which re-extrapolates the fitted tracks to the vertex estimate).
TrackResult processTrack(const McTrack& t, std::mt19937& rngSmear,
                         genfit::Track* fittedTrackOut = nullptr) {
  TrackResult res;
  res.truth = t;

  // Sanity checks: the origin must lie inside the cylinder and the direction
  // must be a unit vector.
  const double r0 = std::hypot(t.origin.x, t.origin.y);
  const double dirLength =
      std::sqrt(t.direction.x * t.direction.x + t.direction.y * t.direction.y +
                t.direction.z * t.direction.z);
  if (r0 > kCylinderRadius + 1e-9 ||
      std::abs(t.origin.z) > kCylinderHalfLength + 1e-9 ||
      std::abs(dirLength - 1.0) > 1e-9) {
    std::cerr << "ERROR: generated track is inconsistent with the geometry!\n";
    res.truthOk = false;
    return res;
  }

  // Hits on the true trajectory (straight for B = 0, helix for B != 0) and a
  // densely sampled trajectory for the plot.
  res.hits = makeHitsAlongTrack(t, kTrackLength, rngSmear);
  res.trajectory = sampleTruthTrajectory(t, kTrackLength, 1.0);

  // Sanity check: path lengths increase, stay within kTrackLength, and the
  // chord origin->hit never exceeds the arc length (true for any curve).
  double prevD = 0.0;
  for (const McHit& h : res.hits) {
    const double chord = std::hypot(h.position.x - t.origin.x,
                                    h.position.y - t.origin.y,
                                    h.position.z - t.origin.z);
    if (h.pathLength <= prevD || h.pathLength > kTrackLength + 1e-9 ||
        chord > h.pathLength + 1e-6) {
      std::cerr << "ERROR: hit is not on the truth trajectory!\n";
      res.truthOk = false;
      return res;
    }
    prevD = h.pathLength;
  }

  // Truth exit from the finite cylinder (sanity: must exist; classified
  // lateral vs end cap for the summary). Analytic for B = 0 (exact),
  // stepping for B != 0.
  const CylinderExit truthExit =
      (kBFieldZKGauss == 0.0) ? exitFromCylinder(t) : truthExitFromHelix(t);
  if (truthExit.pathLength < 0.0) {
    std::cerr << "ERROR: no forward exit from the cylinder found!\n";
    res.truthOk = false;
    return res;
  }
  res.truthExitPath = truthExit.pathLength;
  res.truthExitEndCap = truthExit.throughEndCap;

  // Turn the hits into smeared GenFit measurements, build the GenFit track
  // seeded from the hits only (NOT from the MC truth), and hand the
  // measurements to the track right away (it takes ownership — this way
  // they cannot leak if a later step is skipped).
  std::vector<genfit::SpacepointMeasurement*> measurements =
      makeSmearedMeasurements(res.hits, rngSmear);
  genfit::Track gfTrack = makeGenFitTrackFromHits(measurements, kBFieldZKGauss);
  insertMeasurementsAsPoints(gfTrack, measurements);
  genfit::AbsTrackRep* rep = gfTrack.getTrackRep(0);

  // Cross-check with GenFit (only meaningful for B = 0, where the seed line
  // is straight): extrapolate the seeded state to a reference plane at the
  // analytic exit point of the *seed* line and compare. A failure of this
  // test of GenFit must NOT stop the fit, so it is caught here and only
  // reported.
  if (kBFieldZKGauss == 0.0) {
    const TVectorD seed6 = gfTrack.getStateSeed();
    TVector3 seedDir(seed6[3], seed6[4], seed6[5]);
    seedDir = seedDir.Unit();
    const McTrack seedLine{McPoint3D{seed6[0], seed6[1], seed6[2]},
                           McPoint3D{seedDir.X(), seedDir.Y(), seedDir.Z()}};
    const CylinderExit seedExit = exitFromCylinder(seedLine);
    if (seedExit.pathLength < 0.0) {
      // The smeared seed can lie slightly outside the cylinder and point
      // outward — then the seed line has no forward exit and the cross-check
      // is skipped for this track (not an error; counted in the summary).
      res.seedCrossCheckSkipped = true;
    } else {
      const TVector3 exitPos(seedExit.point.x, seedExit.point.y, seedExit.point.z);
      const genfit::SharedPlanePtr exitPlane(new genfit::DetPlane(exitPos, seedDir));
      try {
        genfit::MeasuredStateOnPlane state(rep);
        rep->setPosMomCov(state, gfTrack.getStateSeed(), gfTrack.getCovSeed());
        const double pathLength = rep->extrapolateToPlane(state, exitPlane);
        const TVector3 gfPos = rep->getPos(state);

        // The exit point must lie on the cylinder surface (lateral: r = R
        // and |z| <= L; end cap: |z| = L and r <= R).
        const double rExit = std::hypot(exitPos.X(), exitPos.Y());
        const bool onLateral = std::abs(rExit - kCylinderRadius) < 1e-6 &&
                               std::abs(seedExit.point.z) <= kCylinderHalfLength + 1e-6;
        const bool onEndCap =
            std::abs(std::abs(seedExit.point.z) - kCylinderHalfLength) < 1e-6 &&
            rExit <= kCylinderRadius + 1e-6;
        if (!onLateral && !onEndCap) {
          std::cerr << "ERROR: exit point is not on the cylinder surface!\n";
          res.truthOk = false;
          return res;
        }
        if (std::abs(pathLength - seedExit.pathLength) > 1e-6 ||
            (gfPos - exitPos).Mag() > 1e-6) {
          std::cerr << "ERROR: GenFit extrapolation disagrees with the analytic exit point!\n";
          res.truthOk = false;
          return res;
        }
      } catch (genfit::Exception& e) {
        // A failure of this test of GenFit is reported and counted, but must
        // NOT stop the fit.
        res.seedCrossCheckFailed = true;
      }
    }
  }

  // Fit the GenFit track (Runge-Kutta rep) to the smeared measurements.
  if (!fitTrack(gfTrack)) {
    return res; // fit did not converge — counted by the caller
  }
  res.fitConverged = true;
  const genfit::FitStatus* status = gfTrack.getFitStatus();
  res.pVal = status->getPVal();
  res.chi2 = status->getChi2();
  res.ndf = status->getNdf();

  // Per-track read-out plane: perpendicular to the fitted track at its POCA
  // to the Z (beam) axis, using only reconstructed information.
  // extrapolateToLine moves the fitted state to the POCA but puts it on a
  // plane *containing* the Z axis (spanned by dir x z and z) — so the
  // read-out plane is built explicitly with the fitted direction as normal,
  // and both fitted and truth states are then extrapolated onto it with
  // extrapolateToPlane (see residuals.h).
  genfit::MeasuredStateOnPlane fitted = gfTrack.getFittedState();
  try {
    rep->extrapolateToLine(fitted, TVector3(0., 0., 0.), TVector3(0., 0., 1.));
  } catch (genfit::Exception&) {
    return res; // no read-out plane for this track
  }
  res.hasReadoutPlane = true;
  const TVector3 poca = rep->getPos(fitted);
  const TVector3 fdir = rep->getDir(fitted);
  const genfit::SharedPlanePtr readoutPlane(new genfit::DetPlane(poca, fdir));

  // Residual and pulls at the read-out plane: fitted vs truth, both
  // extrapolated onto the plane; pulls from the fitted 5D covariance
  // (residuals.h). Keep the full MeasuredStateOnPlane — slicing to
  // StateOnPlane would drop the covariance.
  genfit::Track truthGf = makeTruthGenFitTrack(t);
  genfit::AbsTrackRep* truthRep = truthGf.getTrackRep(0);
  genfit::StateOnPlane truthState(truthRep);
  seedStateAt(truthRep, truthState, TVector3(t.origin.x, t.origin.y, t.origin.z),
              TVector3(t.direction.x * t.momMag, t.direction.y * t.momMag,
                       t.direction.z * t.momMag));
  try {
    const PlaneResidual rres =
        residualAtPlane(fitted, readoutPlane, truthState, rep, truthRep);
    res.resU = rres.u;
    res.resV = rres.v;
    res.pullU = pullU(fitted, rres.u);
    res.pullV = pullV(fitted, rres.v);
  } catch (genfit::Exception&) {
    // extrapolateToPlane can throw; exclude the track instead of dying
    res.residualException = true;
    res.hasReadoutPlane = false;
    return res;
  }

  // Vertex-fit input: point, plane axes and 3x3 position covariance at the
  // read-out plane.
  res.point = rep->getPos(fitted);
  res.axisU = readoutPlane->getU();
  res.axisV = readoutPlane->getV();
  const TMatrixDSym cov6 = rep->get6DCov(fitted);
  // NB: TMatrixDSym assignment does NOT resize ("matrices not compatible"),
  // so size the member explicitly with ResizeTo before filling it.
  res.cov3.ResizeTo(3, 3);
  for (int r = 0; r < 3; ++r)
    for (int c = 0; c < 3; ++c) res.cov3(r, c) = cov6(r, c);

  // Does the fitted central trajectory cross the finite cylinder at all (in
  // either direction)? With the fit uncertainty it might not — a valid
  // outcome, not an error. The definition is the same with and without a
  // field: for B = 0 the fitted trajectory is the straight line through the
  // POCA (analytic check, both directions); for B != 0 step the fitted state
  // (helixCrossesCylinder).
  if (kBFieldZKGauss == 0.0) {
    const McTrack fittedLine{McPoint3D{poca.X(), poca.Y(), poca.Z()},
                             McPoint3D{fdir.X(), fdir.Y(), fdir.Z()}};
    res.crossesCylinder = lineCrossesFiniteCylinder(fittedLine);
  } else {
    res.crossesCylinder = helixCrossesCylinder(rep, fitted, kTrackLength);
  }

  // Hand the fitted track out for the iterative vertex fit (if requested).
  if (fittedTrackOut != nullptr) {
    *fittedTrackOut = std::move(gfTrack);
  }
  return res;
}

int main() {
  // Uniform magnetic field along Z (default 0, see kBFieldZKGauss above) in
  // kGauss, the unit of GenFit's AbsBField interface.
  genfit::FieldManager::getInstance()->init(
      new genfit::ConstField(0., 0., kBFieldZKGauss));

  // Trivial vacuum world for GenFit's material interface. We ignore all
  // material effects of the target (setNoEffects below), but GenFit's
  // Runge-Kutta stepping still expects an initialised material interface,
  // so provide a world that is vacuum everywhere.
  TGeoManager* geom = new TGeoManager("geom", "vacuum world");
  TGeoMedium* vacuum =
      new TGeoMedium("vacuum", 1, new TGeoMaterial("vacuum", 0.0, 0.0, 0.0));
  TGeoVolume* top = geom->MakeBox("top", vacuum, 150.0, 150.0, 150.0);
  geom->SetTopVolume(top);
  geom->CloseGeometry(); // required before navigating the geometry
  genfit::MaterialEffects::getInstance()->init(new genfit::TGeoMaterialInterface());
  genfit::MaterialEffects::getInstance()->setNoEffects(true);

  // Two separate random engines: one for the truth generation, one for the
  // hit smearing. Sharing one engine would make the generated tracks depend
  // on kHitResolution / the number of hits.
  std::mt19937 rngTruth(42);
  std::mt19937 rngSmear(1234);

  std::cout << "Cylindrical target (aligned with the Z axis):\n"
            << "  radius       = " << kCylinderRadius << " cm\n"
            << "  half-length  = " << kCylinderHalfLength << " cm\n"
            << "  full length  = " << 2.0 * kCylinderHalfLength << " cm\n"
            << "  B field      = " << kBFieldZKGauss << " kGauss ("
            << kBFieldZKGauss / 10.0 << " T)\n\n";

  std::cout << kNumEvents << " events, in cm (momenta in GeV/c):\n";

  std::vector<McTrack> tracks;
  std::vector<std::vector<McPoint3D>> trajectories;
  std::vector<std::vector<McHit>> allHits;
  int numTracksTotal = 0;
  int numFitsConverged = 0;
  int numNoCylinderCrossing = 0;
  int numEndCapExits = 0;
  int numSeedCrossCheckSkipped = 0;
  int numSeedCrossCheckFailed = 0;
  int numResidualExceptions = 0;
  std::vector<double> residualsU, residualsV; // at the read-out planes, cm
  std::vector<double> pullsU, pullsV;         // residual / sigma_fit
  std::vector<double> pValues;               // FitStatus::getPVal(), flat in [0,1]
  std::vector<double> vtxPullsX, vtxPullsY, vtxPullsZ; // vertex pulls per axis
  int numVertexFits = 0;
  int numVtxPulls = 0;

  for (int ev = 0; ev < kNumEvents; ++ev) {
    const int nTracks = randomNumTracksPerEvent(rngTruth);
    // One shared vertex per event: all tracks emerge from this point.
    const McPoint3D vertex = randomVertexInCylinder(rngTruth);

    // Per-event storage for the vertex fit: the fitted genfit::Tracks (for
    // the iterative re-anchoring) and their initial POCA read-out plane
    // data (point, plane axes, 3x3 position covariance).
    std::vector<genfit::Track> evFitted;
    std::vector<TVector3> evPoints, evU, evV;
    std::vector<TMatrixDSym> evCovs;
    int nConverged = 0;

    for (int i = 0; i < nTracks; ++i) {
      const McTrack t = randomTrackFromVertex(vertex, rngTruth);
      genfit::Track fittedTrack;
      const TrackResult res = processTrack(t, rngSmear, &fittedTrack);
      tracks.push_back(res.truth);
      trajectories.push_back(res.trajectory);
      allHits.push_back(res.hits);
      ++numTracksTotal;

      if (!res.truthOk) {
        return EXIT_FAILURE; // inconsistent truth generation: abort
      }
      if (res.truthExitEndCap) {
        ++numEndCapExits;
      }
      if (res.seedCrossCheckSkipped) ++numSeedCrossCheckSkipped;
      if (res.seedCrossCheckFailed) ++numSeedCrossCheckFailed;
      if (res.residualException) ++numResidualExceptions;
      if (!res.fitConverged) {
        std::cout << "event " << ev << " track " << i << ": fit did not converge\n";
        continue;
      }
      ++nConverged;
      ++numFitsConverged;
      pValues.push_back(res.pVal);

      if (res.hasReadoutPlane) {
        residualsU.push_back(res.resU);
        residualsV.push_back(res.resV);
        pullsU.push_back(res.pullU);
        pullsV.push_back(res.pullV);
        if (!res.crossesCylinder) {
          ++numNoCylinderCrossing;
        }
        evFitted.push_back(std::move(fittedTrack));
        evPoints.push_back(res.point);
        evU.push_back(res.axisU);
        evV.push_back(res.axisV);
        evCovs.push_back(res.cov3);
      }
    }

    // Vertex fit for this event: iterative, re-anchoring each fitted track at
    // the current vertex estimate (see vertex.h; GFRave is not available in
    // the current image). The vertex residual/pull is taken with respect to
    // the true vertex.
    std::cout << "event " << ev << ": " << nTracks << " tracks, " << nConverged
              << " fits converged";
    if (!evPoints.empty()) {
      const VertexFitResult vtx = fitVertexIterative(evFitted, evPoints, evU, evV, evCovs);
      if (vtx.valid) {
        ++numVertexFits;
        const TVector3 trueVertex(vertex.x, vertex.y, vertex.z);
        const TVector3 vres = vtx.position - trueVertex;
        // Vertex pulls only for events with >= 2 FITTED tracks (a one-track
        // "vertex" is just the POCA and is unstable along the track
        // direction) and only if the covariance diagonal is positive.
        if (evPoints.size() >= 2 && vtx.cov(0, 0) > 0.0 && vtx.cov(1, 1) > 0.0 &&
            vtx.cov(2, 2) > 0.0) {
          const double pullX = vres.X() / std::sqrt(vtx.cov(0, 0));
          const double pullY = vres.Y() / std::sqrt(vtx.cov(1, 1));
          const double pullZ = vres.Z() / std::sqrt(vtx.cov(2, 2));
          vtxPullsX.push_back(pullX);
          vtxPullsY.push_back(pullY);
          vtxPullsZ.push_back(pullZ);
          ++numVtxPulls;
          std::cout << ", vertex residual (" << vres.X() << ", " << vres.Y() << ", "
                    << vres.Z() << ") cm, pulls (" << pullX << ", " << pullY << ", "
                    << pullZ << ")";
        } else if (evPoints.size() == 1) {
          std::cout << ", single fitted track: vertex = POCA, no vertex residual/pull";
        }
      }
    }
    std::cout << "\n";
  }

  std::cout << "\nTracks total: " << numTracksTotal
            << ", fits converged: " << numFitsConverged << " / " << numTracksTotal
            << ", fitted tracks not crossing the cylinder: " << numNoCylinderCrossing
            << ", truth exits through end caps: " << numEndCapExits << "\n"
            << "Seed-line exit cross-check (B = 0 only): skipped for "
            << numSeedCrossCheckSkipped << " tracks (seed first hit outside the"
            << " cylinder, pointing outward), GenFit disagreement/exception for "
            << numSeedCrossCheckFailed << ", residualAtPlane exceptions: "
            << numResidualExceptions << "\n";

  // Histogram the residuals and pulls at the read-out planes. Expectations
  // (see residuals.h): residuals centered at 0 and not skewed; pulls centered
  // at 0 with width 1; p-values flat in [0,1] (mean ~ 0.5).
  TH1D hResU("hResU", "Residual at read-out plane (U);residual [cm];tracks", 100, -0.5, 0.5);
  TH1D hResV("hResV", "Residual at read-out plane (V);residual [cm];tracks", 100, -0.5, 0.5);
  TH1D hPullU("hPullU", "Pull at read-out plane (U);pull;tracks", 100, -5.0, 5.0);
  TH1D hPullV("hPullV", "Pull at read-out plane (V);pull;tracks", 100, -5.0, 5.0);
  TH1D hVtxPullX("hVtxPullX", "Vertex pull (x);pull;events", 100, -5.0, 5.0);
  TH1D hVtxPullY("hVtxPullY", "Vertex pull (y);pull;events", 100, -5.0, 5.0);
  TH1D hVtxPullZ("hVtxPullZ", "Vertex pull (z);pull;events", 100, -5.0, 5.0);
  for (std::size_t k = 0; k < residualsU.size(); ++k) {
    hResU.Fill(residualsU[k]);
    hResV.Fill(residualsV[k]);
    hPullU.Fill(pullsU[k]);
    hPullV.Fill(pullsV[k]);
  }
  for (std::size_t k = 0; k < vtxPullsX.size(); ++k) {
    hVtxPullX.Fill(vtxPullsX[k]);
    hVtxPullY.Fill(vtxPullsY[k]);
    hVtxPullZ.Fill(vtxPullsZ[k]);
  }

  double pValMean = 0.0;
  for (const double p : pValues) pValMean += p;
  if (!pValues.empty()) pValMean /= pValues.size();

  std::cout << "Residual U: mean " << hResU.GetMean() << " +- " << hResU.GetMeanError()
            << " cm, RMS " << hResU.GetRMS() << " cm, entries " << hResU.GetEntries() << "\n"
            << "Residual V: mean " << hResV.GetMean() << " +- " << hResV.GetMeanError()
            << " cm, RMS " << hResV.GetRMS() << " cm, entries " << hResV.GetEntries() << "\n"
            << "Pull U:     mean " << hPullU.GetMean() << " +- " << hPullU.GetMeanError()
            << ", RMS " << hPullU.GetRMS() << "\n"
            << "Pull V:     mean " << hPullV.GetMean() << " +- " << hPullV.GetMeanError()
            << ", RMS " << hPullV.GetRMS() << "\n"
            << "p-value:    mean " << pValMean << " (expect ~0.5 if flat)\n"
            << "Vertex fits: " << numVertexFits << " (pulls from events with >= 2 fitted tracks: "
            << numVtxPulls << "), vertex pull RMS (x/y/z): "
            << hVtxPullX.GetRMS() << " / " << hVtxPullY.GetRMS() << " / "
            << hVtxPullZ.GetRMS() << " (expect ~1)\n";

  gROOT->SetBatch(kTRUE);
  {
    TCanvas resCanvas("resCanvas", "Residuals at the read-out planes", 900, 450);
    resCanvas.Divide(2, 1);
    resCanvas.cd(1);
    hResU.SetLineColor(kBlue);
    hResU.Draw();
    resCanvas.cd(2);
    hResV.SetLineColor(kRed);
    hResV.Draw();
    resCanvas.SaveAs("residuals.png");
    resCanvas.SaveAs("residuals.pdf");
  }
  {
    TCanvas pullCanvas("pullCanvas", "Pulls at the read-out planes", 900, 450);
    pullCanvas.Divide(2, 1);
    pullCanvas.cd(1);
    hPullU.SetLineColor(kBlue);
    hPullU.Draw();
    pullCanvas.cd(2);
    hPullV.SetLineColor(kRed);
    hPullV.Draw();
    pullCanvas.SaveAs("pulls.png");
    pullCanvas.SaveAs("pulls.pdf");
  }
  {
    TCanvas vtxCanvas("vtxCanvas", "Vertex pulls", 1200, 450);
    vtxCanvas.Divide(3, 1);
    vtxCanvas.cd(1);
    hVtxPullX.SetLineColor(kBlue);
    hVtxPullX.Draw();
    vtxCanvas.cd(2);
    hVtxPullY.SetLineColor(kRed);
    hVtxPullY.Draw();
    vtxCanvas.cd(3);
    hVtxPullZ.SetLineColor(kGreen + 2);
    hVtxPullZ.Draw();
    vtxCanvas.SaveAs("vertex_pulls.png");
    vtxCanvas.SaveAs("vertex_pulls.pdf");
  }
  std::cout << "Wrote residuals.png/.pdf, pulls.png/.pdf and vertex_pulls.png/.pdf\n";

  // Visualize the tracks: polylines through the sampled true trajectories
  // (cut off after kTrackLength cm), hits as markers, and a wireframe of the
  // cylindrical target. A second, zoomed plot shows the target region.
  drawTracks(tracks, trajectories, allHits, "tracks_cylinder");
  drawTracks(tracks, trajectories, allHits, "tracks_cylinder_zoom", 12.0);
  std::cout << "Wrote visualization to tracks_cylinder.png / tracks_cylinder.pdf\n"
            << "and a zoomed view to tracks_cylinder_zoom.png / tracks_cylinder_zoom.pdf\n";

  return EXIT_SUCCESS;
}
