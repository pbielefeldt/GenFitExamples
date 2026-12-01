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
// truth is histogrammed there, and a per-event vertex fit (vertex.h,
// iterative) is compared to the true vertex.
//
// Command line: --events N (default 2000), --bfield B in kGauss (default 0).

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <TRandom3.h>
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

// Run settings (defaults; overridable on the command line, see main).
// Number of events to generate. 2000 (10x the earlier 200) so that the
// residual/pull histograms have enough statistics to tell whether the means
// are consistent with 0 at the ~1/sqrt(N) level (residual centered at 0 and
// not skewed, pull width 1).
constexpr int kDefaultNumEvents = 2000;
// Magnetic field along Z, in kGauss — GenFit's AbsBField interface works in
// kGauss (10 kGauss = 1 Tesla). Default 0: tracks stay straight lines and
// the hits carry no information on q/p, so the fitted momentum is then only
// constrained by the seed prior and must not be read as physics. Set
// non-zero (e.g. 15.0 for 1.5 T) to test the effect of a field: the truth
// becomes a helix, the seed a three-point helix fit, and q/p becomes
// measurable from the curvature.
constexpr double kDefaultBFieldZKGauss = 0.0;

// Runtime run settings, set from the command line in main() before anything
// else happens.
int gNumEvents = kDefaultNumEvents;
double gBFieldZKGauss = kDefaultBFieldZKGauss;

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
// by stepping a stack truth rep (coarse 0.5 cm steps — only used for the
// sanity check and the lateral/end-cap count, not for precision).
inline CylinderExit truthExitFromHelix(const McTrack& t, double maxPath = 500.0) {
  genfit::RKTrackRep rep(pdgFromCharge(t.charge), +1);
  genfit::StateOnPlane state(&rep);
  seedTruthState(&rep, state, t);

  CylinderExit exit{TVector3(0.0, 0.0, 0.0), -1.0, false};
  try {
    for (double d = 0.0; d <= maxPath; d += 0.5) {
      if (d > 0.0) rep.extrapolateBy(state, 0.5);
      const TVector3 p = rep.getPos(state);
      const double r = std::hypot(p.X(), p.Y());
      if (r > kCylinderRadius + 1e-6 || std::abs(p.Z()) > kCylinderHalfLength + 1e-6) {
        exit.pathLength = d;
        exit.throughEndCap =
            std::abs(p.Z()) > kCylinderHalfLength + 1e-6 && r <= kCylinderRadius + 1e-6;
        exit.point = p;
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
  std::vector<McHit> hits;        // only filled if keepForPlot
  std::vector<TVector3> trajectory; // only filled if keepForPlot
  bool truthOk = true;        // truth sanity checks passed
  bool fitConverged = false;  // Kalman fit converged
  bool hasReadoutPlane = false; // fitted state could be extrapolated to the POCA
  bool crossesCylinder = true;  // fitted central trajectory crosses the finite cylinder
  bool residualException = false; // residualAtPlane threw (track excluded)
  double truthExitPath = -1.0;  // forward exit path length of the truth, cm
  bool truthExitEndCap = false; // truth exits through a flat end (not lateral)
  double pVal = 0.0;
  double resU = 0.0, resV = 0.0;   // residual at the read-out plane, cm
  double pullU = 0.0, pullV = 0.0; // residual / sigma_fit
  // Vertex-fit input at the read-out plane (only if hasReadoutPlane):
  TVector3 point, axisU, axisV;
  TMatrixDSym cov3;
};

// Generate the hits for one truth track, fit them with GenFit, and evaluate
// the read-out plane residual/pull and the cylinder-crossing check.
// keepForPlot: store hits/trajectory in the result (only needed for the
// first kMaxTracksToPlot tracks). If fittedTrackOut is given and the fit
// converged with a read-out plane, the fitted genfit::Track is moved into
// it (needed for the iterative vertex fit, which re-extrapolates the fitted
// tracks to the vertex estimate; genfit::Track has no move constructor, so
// the pointer is moved instead of the track).
TrackResult processTrack(const McTrack& t, TRandom3& rngTruth,
                         TRandom3& rngSmear, bool keepForPlot,
                         std::unique_ptr<genfit::Track>* fittedTrackOut = nullptr) {
  TrackResult res;
  res.truth = t;

  // Sanity checks: the origin must lie inside the cylinder and the direction
  // must be a unit vector.
  const double r0 = std::hypot(t.origin.X(), t.origin.Y());
  if (r0 > kCylinderRadius + 1e-9 ||
      std::abs(t.origin.Z()) > kCylinderHalfLength + 1e-9 ||
      std::abs(t.direction.Mag() - 1.0) > 1e-9) {
    std::cerr << "ERROR: generated track is inconsistent with the geometry!\n";
    res.truthOk = false;
    return res;
  }

  // Hits on the true trajectory (straight for B = 0, helix for B != 0) and a
  // densely sampled trajectory for the plot. The hit spacing is part of the
  // truth generation, so it draws from rngTruth; only the smearing uses
  // rngSmear.
  res.hits = makeHitsAlongTrack(t, kTrackLength, rngTruth);
  if (keepForPlot) {
    res.trajectory = sampleTruthTrajectory(t, kTrackLength, 1.0);
  }

  // Sanity check: path lengths increase, stay within kTrackLength, and the
  // chord origin->hit never exceeds the arc length (true for any curve).
  double prevD = 0.0;
  for (const McHit& h : res.hits) {
    const double chord = (h.position - t.origin).Mag();
    if (h.pathLength <= prevD || h.pathLength > kTrackLength + 1e-9 ||
        chord > h.pathLength + 1e-6) {
      std::cerr << "ERROR: hit is not on the truth trajectory!\n";
      res.truthOk = false;
      return res;
    }
    prevD = h.pathLength;
  }

  // No hits -> nothing to fit (cannot happen with the default spacing and
  // kTrackLength, but guard the measurements.front()/back() calls below).
  if (res.hits.empty()) {
    std::cerr << "ERROR: hit generation produced no hits!\n";
    res.truthOk = false;
    return res;
  }

  // Truth exit from the finite cylinder (sanity: must exist; classified
  // lateral vs end cap for the summary). Analytic for B = 0 (exact),
  // stepping for B != 0.
  const CylinderExit truthExit =
      (gBFieldZKGauss == 0.0) ? exitFromCylinder(t) : truthExitFromHelix(t);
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
  int pdg;
  TVector3 posSeed, momSeed;
  makeSeedFromHits(measurements, gBFieldZKGauss, pdg, posSeed, momSeed);
  // +1: propagate along the momentum direction.
  std::unique_ptr<genfit::Track> gfTrack(
      new genfit::Track(new genfit::RKTrackRep(pdg, +1), posSeed, momSeed));
  // Loose covariance seed (the fitter needs one; extrapolation does not).
  // Must be big enough not to bias the fit.
  TMatrixDSym covSeed(6);
  covSeed(0, 0) = 1.0;   covSeed(1, 1) = 1.0;   covSeed(2, 2) = 1.0;   // 1 cm
  covSeed(3, 3) = 1.0;   covSeed(4, 4) = 1.0;   covSeed(5, 5) = 1.0;   // (1 GeV/c)^2
  gfTrack->setCovSeed(covSeed);
  insertMeasurementsAsPoints(*gfTrack, measurements);
  genfit::AbsTrackRep* rep = gfTrack->getTrackRep(0);

  // Fit the GenFit track (Runge-Kutta rep) to the smeared measurements.
  if (!fitTrack(*gfTrack)) {
    return res; // fit did not converge — counted by the caller
  }
  res.fitConverged = true;
  res.pVal = gfTrack->getFitStatus()->getPVal();

  // Per-track read-out plane: perpendicular to the fitted track at its POCA
  // to the Z (beam) axis, using only reconstructed information.
  // extrapolateToLine moves the fitted state to the POCA but puts it on a
  // plane *containing* the Z axis (spanned by dir x z and z) — so the
  // read-out plane is built explicitly with the fitted direction as normal,
  // and both fitted and truth states are then extrapolated onto it with
  // extrapolateToPlane (see residuals.h).
  // Caveat: for tracks nearly parallel to the Z axis the POCA to the Z axis
  // is ill-defined and can lie far outside the target; the plane is still
  // well-defined (perpendicular to the fitted track), only its anchor point
  // is poorly constrained.
  genfit::MeasuredStateOnPlane fitted = gfTrack->getFittedState();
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
  genfit::RKTrackRep truthRep(pdgFromCharge(t.charge), +1); // stack rep
  genfit::StateOnPlane truthState(&truthRep);
  seedTruthState(&truthRep, truthState, t);
  try {
    const PlaneResidual rres =
        residualAtPlane(fitted, readoutPlane, truthState, rep, &truthRep);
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
  if (gBFieldZKGauss == 0.0) {
    const McTrack fittedLine{poca, fdir, 1.0, +1};
    res.crossesCylinder = lineCrossesFiniteCylinder(fittedLine);
  } else {
    res.crossesCylinder = helixCrossesCylinder(rep, fitted, kTrackLength);
  }

  // Hand the fitted track out for the iterative vertex fit (if requested) —
  // move the unique_ptr, not the track (genfit::Track has no move ctor).
  if (fittedTrackOut != nullptr) {
    *fittedTrackOut = std::move(gfTrack);
  }
  return res;
}

int main(int argc, char** argv) {
  // Command line: --events N (default 2000), --bfield B in kGauss (default 0).
  // Values are validated (atoi("abc") == 0 would silently run 0 events).
  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    if ((arg == "--events" || arg == "--bfield") && i + 1 < argc) {
      const std::string val = argv[++i];
      char* end = nullptr;
      const double v = std::strtod(val.c_str(), &end);
      if (end == val.c_str() || *end != '\0') {
        std::cerr << "ERROR: invalid value for " << arg << ": '" << val << "'\n";
        return EXIT_FAILURE;
      }
      if (arg == "--events") {
        if (v < 1.0 || v > 1e9) {
          std::cerr << "ERROR: --events must be a positive integer, got '" << val
                    << "'\n";
          return EXIT_FAILURE;
        }
        gNumEvents = static_cast<int>(v);
      } else {
        gBFieldZKGauss = v;
      }
    } else {
      std::cerr << "usage: " << argv[0] << " [--events N] [--bfield KGAUSS]\n";
      return EXIT_FAILURE;
    }
  }

  // Uniform magnetic field along Z (default 0, see gBFieldZKGauss above) in
  // kGauss, the unit of GenFit's AbsBField interface.
  genfit::FieldManager::getInstance()->init(
      new genfit::ConstField(0., 0., gBFieldZKGauss));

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

  // Two separate random engines: one for the truth generation (including the
  // hit spacings), one for the hit smearing. Sharing one engine would make
  // the generated tracks depend on kHitResolution / the number of hits.
  TRandom3 rngTruth(42); // fixed seed: reproducible
  TRandom3 rngSmear(1234);

  std::cout << "Cylindrical target (aligned with the Z axis):\n"
            << "  radius       = " << kCylinderRadius << " cm\n"
            << "  half-length  = " << kCylinderHalfLength << " cm\n"
            << "  full length  = " << 2.0 * kCylinderHalfLength << " cm\n"
            << "  B field      = " << gBFieldZKGauss << " kGauss ("
            << gBFieldZKGauss / 10.0 << " T)\n\n";

  std::cout << gNumEvents << " events, in cm (momenta in GeV/c):\n";

  // Plot data: only the first kMaxTracksToPlot tracks are stored/drawn.
  std::vector<McTrack> tracks;
  std::vector<std::vector<TVector3>> trajectories;
  std::vector<std::vector<McHit>> allHits;
  int numTracksTotal = 0;
  int numFitsConverged = 0;
  int numNoCylinderCrossing = 0;
  int numEndCapExits = 0;
  int numResidualExceptions = 0;
  std::vector<double> residualsU, residualsV; // at the read-out planes, cm
  std::vector<double> pullsU, pullsV;         // residual / sigma_fit
  // FitStatus::getPVal(). Expected flat in [0,1] with a field; at B = 0 it is
  // NOT flat: GenFit reports NDF = 2N - 5, but q/p is unconstrained without
  // a field, so chi2 really has 2N - 4 degrees of freedom and the p-value mean
  // sits below 0.5 (expected effect, see CONTRIBUTING.md).
  std::vector<double> pValues;
  std::vector<double> vtxPullsX, vtxPullsY, vtxPullsZ; // vertex pulls per axis
  int numVertexFits = 0;

  for (int ev = 0; ev < gNumEvents; ++ev) {
    const int nTracks = randomNumTracksPerEvent(rngTruth);
    // One shared vertex per event: all tracks emerge from this point.
    const TVector3 vertex = randomVertexInCylinder(rngTruth);

    // Per-event storage for the vertex fit: the fitted genfit::Tracks (for
    // the iterative re-anchoring) and their initial POCA read-out plane
    // data (point, plane axes, 3x3 position covariance).
    std::vector<std::unique_ptr<genfit::Track>> evFitted;
    std::vector<TVector3> evPoints, evU, evV;
    std::vector<TMatrixDSym> evCovs;
    int nConverged = 0;

    for (int i = 0; i < nTracks; ++i) {
      const McTrack t = randomTrackFromVertex(vertex, rngTruth);
      const bool keepForPlot = tracks.size() < kMaxTracksToPlot;
      std::unique_ptr<genfit::Track> fittedTrack;
      const TrackResult res =
          processTrack(t, rngTruth, rngSmear, keepForPlot, &fittedTrack);
      if (keepForPlot) {
        tracks.push_back(res.truth);
        trajectories.push_back(res.trajectory);
        allHits.push_back(res.hits);
      }
      ++numTracksTotal;

      if (!res.truthOk) {
        return EXIT_FAILURE; // inconsistent truth generation: abort
      }
      if (res.truthExitEndCap) {
        ++numEndCapExits;
      }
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
        const TVector3 vres = vtx.position - vertex;
        // Vertex fits/pulls only for events with >= 2 FITTED tracks: a
        // one-track "vertex" is just the POCA to the Z axis, whose covariance
        // is rank 2 (zero variance along the track) and which does not
        // estimate a vertex — it is printed as such, not counted as a fit.
        if (evPoints.size() >= 2 && vtx.cov(0, 0) > 0.0 && vtx.cov(1, 1) > 0.0 &&
            vtx.cov(2, 2) > 0.0) {
          ++numVertexFits;
          const double pullX = vres.X() / std::sqrt(vtx.cov(0, 0));
          const double pullY = vres.Y() / std::sqrt(vtx.cov(1, 1));
          const double pullZ = vres.Z() / std::sqrt(vtx.cov(2, 2));
          vtxPullsX.push_back(pullX);
          vtxPullsY.push_back(pullY);
          vtxPullsZ.push_back(pullZ);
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
            << ", truth exits through end caps: " << numEndCapExits
            << ", residualAtPlane exceptions: " << numResidualExceptions << "\n";

  // Histogram the residuals, pulls and p-values at the read-out planes.
  // Expectations (see residuals.h): residuals centered at 0 and not skewed;
  // pulls centered at 0 with width 1; p-values flat in [0,1] only WITH a
  // field — at B = 0 the mean sits below 0.5 because q/p is unconstrained
  // (NDF = 2N - 5 reported, 2N - 4 real; see CONTRIBUTING.md). Ranges are
  // wider than the acceptance cuts so GetRMS() sees the full distribution.
  TH1D hResU("hResU", "Residual at read-out plane (U);residual [cm];tracks", 100, -0.5, 0.5);
  TH1D hResV("hResV", "Residual at read-out plane (V);residual [cm];tracks", 100, -0.5, 0.5);
  TH1D hPullU("hPullU", "Pull at read-out plane (U);pull;tracks", 100, -5.0, 5.0);
  TH1D hPullV("hPullV", "Pull at read-out plane (V);pull;tracks", 100, -5.0, 5.0);
  TH1D hPVal("hPVal", "Fit p-value;p-value;tracks", 50, 0.0, 1.0);
  TH1D hVtxPullX("hVtxPullX", "Vertex pull (x);pull;events", 100, -5.0, 5.0);
  TH1D hVtxPullY("hVtxPullY", "Vertex pull (y);pull;events", 100, -5.0, 5.0);
  TH1D hVtxPullZ("hVtxPullZ", "Vertex pull (z);pull;events", 100, -5.0, 5.0);
  for (std::size_t k = 0; k < residualsU.size(); ++k) {
    hResU.Fill(residualsU[k]);
    hResV.Fill(residualsV[k]);
    hPullU.Fill(pullsU[k]);
    hPullV.Fill(pullsV[k]);
  }
  for (const double p : pValues) hPVal.Fill(p);
  for (std::size_t k = 0; k < vtxPullsX.size(); ++k) {
    hVtxPullX.Fill(vtxPullsX[k]);
    hVtxPullY.Fill(vtxPullsY[k]);
    hVtxPullZ.Fill(vtxPullsZ[k]);
  }

  std::cout << "Residual U: mean " << hResU.GetMean() << " +- " << hResU.GetMeanError()
            << " cm, RMS " << hResU.GetRMS() << " cm, entries " << hResU.GetEntries() << "\n"
            << "Residual V: mean " << hResV.GetMean() << " +- " << hResV.GetMeanError()
            << " cm, RMS " << hResV.GetRMS() << " cm, entries " << hResV.GetEntries() << "\n"
            << "Pull U:     mean " << hPullU.GetMean() << " +- " << hPullU.GetMeanError()
            << ", RMS " << hPullU.GetRMS() << "\n"
            << "Pull V:     mean " << hPullV.GetMean() << " +- " << hPullV.GetMeanError()
            << ", RMS " << hPullV.GetRMS() << "\n"
            << "p-value:    mean " << hPVal.GetMean() << " +- " << hPVal.GetMeanError()
            << ", RMS " << hPVal.GetRMS()
            << " (flat ~0.5 only with a field; at B = 0 expect < 0.5, see above)\n"
            << "Vertex fits (events with >= 2 fitted tracks): " << numVertexFits
            << ", vertex pull RMS (x/y/z): "
            << hVtxPullX.GetRMS() << " / " << hVtxPullY.GetRMS() << " / "
            << hVtxPullZ.GetRMS() << " (expect ~1)\n";

  // Under/overflow counts (CONTRIBUTING.md convention): GetRMS()/GetMean()
  // ignore out-of-range entries, so they must be visible.
  const auto underOverflow = [](const TH1D& h) {
    return h.GetBinContent(0) + h.GetBinContent(h.GetNbinsX() + 1);
  };
  std::cout << "Under+overflow  res U/V: " << underOverflow(hResU) << " / "
            << underOverflow(hResV) << ", pull U/V: " << underOverflow(hPullU) << " / "
            << underOverflow(hPullV) << ", vtx pulls: " << underOverflow(hVtxPullX) << " / "
            << underOverflow(hVtxPullY) << " / " << underOverflow(hVtxPullZ) << "\n";

  // Statistical checks — the exit code reflects them, so the CTest entries
  // are real tests, not smoke tests. Bands are several sigma wide even at the
  // 100-event CTest sample (pull-RMS error ~ 1/sqrt(2N)).
  int nFailedChecks = 0;
  const auto checkStat = [&](bool ok, const std::string& what) {
    if (!ok) {
      ++nFailedChecks;
      std::cout << "  CHECK FAILED: " << what << "\n";
    }
  };
  checkStat(numFitsConverged == numTracksTotal, "all fits converged");
  checkStat(std::abs(hResU.GetMean()) < 5 * hResU.GetMeanError() &&
                std::abs(hResV.GetMean()) < 5 * hResV.GetMeanError(),
            "residual means consistent with 0");
  checkStat(hPullU.GetRMS() > 0.7 && hPullU.GetRMS() < 1.3 &&
                hPullV.GetRMS() > 0.7 && hPullV.GetRMS() < 1.3,
            "pull RMS ~ 1 (fitted covariance consistent)");
  checkStat(underOverflow(hResU) == 0 && underOverflow(hResV) == 0 &&
                underOverflow(hPullU) == 0 && underOverflow(hPullV) == 0,
            "no under/overflow in track histograms");
  if (hVtxPullX.GetEntries() > 20) {
    checkStat(hVtxPullX.GetRMS() > 0.5 && hVtxPullX.GetRMS() < 1.5 &&
                  hVtxPullY.GetRMS() > 0.5 && hVtxPullY.GetRMS() < 1.5 &&
                  hVtxPullZ.GetRMS() > 0.5 && hVtxPullZ.GetRMS() < 1.5,
              "vertex pull RMS ~ 1");
  }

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
    TCanvas pvalCanvas("pvalCanvas", "Fit p-values", 600, 450);
    hPVal.SetLineColor(kBlue);
    hPVal.Draw();
    pvalCanvas.SaveAs("pvalues.png");
    pvalCanvas.SaveAs("pvalues.pdf");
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
  std::cout << "Wrote residuals, pulls, pvalues and vertex_pulls .png/.pdf\n";

  // Visualize the (up to kMaxTracksToPlot) stored tracks: polylines through
  // the sampled true trajectories (cut off after kTrackLength cm), hits as
  // markers, and a wireframe of the cylindrical target. A second, zoomed
  // plot shows the target region.
  drawTracks(tracks, trajectories, allHits, "tracks_cylinder");
  drawTracks(tracks, trajectories, allHits, "tracks_cylinder_zoom", 12.0);
  std::cout << "Wrote visualization to tracks_cylinder.png / tracks_cylinder.pdf\n"
            << "and a zoomed view to tracks_cylinder_zoom.png / tracks_cylinder_zoom.pdf\n";

  if (nFailedChecks == 0) {
    std::cout << "ALL CHECKS PASSED\n";
    return EXIT_SUCCESS;
  }
  std::cout << nFailedChecks << " CHECKS FAILED\n";
  return EXIT_FAILURE;
}
