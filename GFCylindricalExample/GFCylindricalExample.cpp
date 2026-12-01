// GFCylindricalExample
//
// Events with tracks emerging from a cylindrical target (aligned with the Z
// axis):
//  - emergence points are uniform inside the cylinder volume,
//  - directions are uniform in 4*pi (isotropic),
//  - each event has a random number of tracks (50% 1, 30% 2, 15% 3, 5% 4).
// Accepted simplifications (see tracks.h): no beam geometry, no weakening of
// the beam through the target, no material effects of the target.
//
// Each generated track is converted into a GenFit2 track (genfit::Track with
// a genfit::RKTrackRep, seeded with a deliberately smeared truth seed — see
// genfit_tracks.h). The forward exit point from the finite cylinder is
// computed analytically (exitFromCylinder) and cross-checked by extrapolating
// the GenFit state to a reference plane at that point. The track is then
// fitted to its (smeared) hits with a Kalman fitter, a per-track read-out
// plane is defined at the fitted POCA to the Z axis, and the residual/pull
// with respect to the truth is histogrammed.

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
// Number of events to generate. 200 (rather than 25) so that the
// residual/pull histograms have enough statistics to check the expectations
// (residual centered at 0 and not skewed, pull width 1).
constexpr int kNumEvents = 200;
// Magnetic field along Z, in Tesla. Default 0: tracks stay straight lines.
// Set non-zero to test the effect of a field on the residuals/pulls — note
// that the Monte-Carlo truth is generated as straight lines, so with B != 0
// the truth is no longer exact (the exit cross-check below is skipped then),
// and q/p becomes measurable from the curvature.
constexpr double kBFieldZ = 0.0;

int main() {
  // Uniform magnetic field along Z (default 0, see kBFieldZ above). With
  // B = 0 the hits carry no information on q/p, so the fitted momentum is
  // only constrained by the seed prior and must not be read as physics.
  genfit::FieldManager::getInstance()->init(new genfit::ConstField(0., 0., kBFieldZ));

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
  // hit smearing and the seed smearing. Sharing one engine would make the
  // generated tracks depend on kHitResolution / the number of hits.
  std::mt19937 rngTruth(42);
  std::mt19937 rngSmear(1234);

  std::cout << "Cylindrical target (aligned with the Z axis):\n"
            << "  radius       = " << kCylinderRadius << " cm\n"
            << "  half-length  = " << kCylinderHalfLength << " cm\n"
            << "  full length  = " << 2.0 * kCylinderHalfLength << " cm\n\n";

  // Generate the events. tracks/allHits are flat lists over all events,
  // used for the visualization.
  std::cout << kNumEvents << " events, in cm (momenta in GeV/c):\n";

  std::vector<McTrack> tracks;
  std::vector<std::vector<McHit>> allHits;
  int numTracksTotal = 0;
  int numFitsConverged = 0;
  int numNoCylinderCrossing = 0;
  std::vector<double> residualsU, residualsV; // at the read-out planes, cm
  std::vector<double> pullsU, pullsV;         // residual / sigma_fit
  std::vector<double> pValues;               // FitStatus::getPVal(), flat in [0,1]
  std::vector<double> vtxPullsX, vtxPullsY, vtxPullsZ; // vertex pulls per axis
  int numVertexFits = 0;

  for (int ev = 0; ev < kNumEvents; ++ev) {
    const int nTracks = randomNumTracksPerEvent(rngTruth);
    // One shared vertex per event: all tracks emerge from this point.
    const McPoint3D vertex = randomVertexInCylinder(rngTruth);

    // Per-event storage of the fitted tracks' read-out plane data, for the
    // vertex fit: POCA point, plane axes, 3x3 position covariance.
    std::vector<TVector3> evPoints, evU, evV;
    std::vector<TMatrixDSym> evCovs;

    for (int i = 0; i < nTracks; ++i) {
      const McTrack t = randomTrackFromVertex(vertex, rngTruth);
      tracks.push_back(t);
      ++numTracksTotal;

      // Hits along the track, spaced by rand(0.5..1.5) cm up to kTrackLength.
      // Simplification (see hits.h): the "detector" also fills the target.
      const std::vector<McHit> hits = makeHitsAlongTrack(t, kTrackLength, rngSmear);
      allHits.push_back(hits);

      // Sanity check: every hit must lie on the track line at its path length.
      for (const McHit& h : hits) {
        const double dx = h.position.x - t.origin.x;
        const double dy = h.position.y - t.origin.y;
        const double dz = h.position.z - t.origin.z;
        const double dist = std::sqrt(dx * dx + dy * dy + dz * dz);
        if (std::abs(dist - h.pathLength) > 1e-9 || h.pathLength > kTrackLength) {
          std::cerr << "ERROR: hit is not on the track!\n";
          return EXIT_FAILURE;
        }
      }

      // Sanity checks: the origin must lie inside the cylinder and the
      // direction must be a unit vector. Abort if anything is inconsistent.
      const double r = std::sqrt(t.origin.x * t.origin.x + t.origin.y * t.origin.y);
      const double dirLength =
          std::sqrt(t.direction.x * t.direction.x + t.direction.y * t.direction.y +
                    t.direction.z * t.direction.z);
      if (r > kCylinderRadius + 1e-9 ||
          std::abs(t.origin.z) > kCylinderHalfLength + 1e-9 ||
          std::abs(dirLength - 1.0) > 1e-9) {
        std::cerr << "ERROR: generated track is inconsistent with the geometry!\n";
        return EXIT_FAILURE;
      }

      // Turn the hits into smeared GenFit measurements, then build the GenFit
      // track seeded from the first/last smeared hit (NOT from the MC truth;
      // charged pion hypothesis, 1 GeV/c seed momentum — see genfit_tracks.h).
      std::vector<genfit::SpacepointMeasurement*> measurements =
          makeSmearedMeasurements(hits, rngSmear);
      genfit::Track gfTrack = makeGenFitTrackFromHits(measurements);
      genfit::AbsTrackRep* rep = gfTrack.getTrackRep(0);

      // Seed a measured GenFit state from the track's own 6D seed and
      // covariance seed (set in makeGenFitTrack). setPosMomCov converts them
      // into the 5D rep state + covariance on a DetPlane at the position with
      // the momentum as its normal.
      genfit::MeasuredStateOnPlane state(rep);
      rep->setPosMomCov(state, gfTrack.getStateSeed(), gfTrack.getCovSeed());

      // Forward exit from the finite cylinder (lateral surface or flat end),
      // computed analytically because GenFit's extrapolateToCylinder only
      // sees an infinite cylinder and may return a crossing behind the track.
      const CylinderExit exit = exitFromCylinder(t);
      if (exit.pathLength < 0.0) {
        std::cerr << "ERROR: no forward exit from the cylinder found!\n";
        return EXIT_FAILURE;
      }

      // Cross-check with GenFit: extrapolate the seeded state to a reference
      // plane at the exit point of the *seed* line and compare. (The seed is
      // smeared, so the check must use the seed line, not the truth line; the
      // truth exit is only reported.) Only valid for B = 0: with a magnetic
      // field the seed line is straight but GenFit propagates it on a helix,
      // so there is no analytic exit to compare against.
      const TVectorD seed6 = gfTrack.getStateSeed();
      TVector3 seedDir(seed6[3], seed6[4], seed6[5]);
      seedDir = seedDir.Unit();
      const McTrack seedLine{McPoint3D{seed6[0], seed6[1], seed6[2]},
                             McPoint3D{seedDir.X(), seedDir.Y(), seedDir.Z()}};
      const CylinderExit seedExit = exitFromCylinder(seedLine);
      if (seedExit.pathLength < 0.0) {
        // The smeared seed can lie slightly outside the cylinder and point
        // outward — then there is no forward exit of the seed line and the
        // GenFit cross-check below is skipped for this track (not an error).
        std::cout << "event " << ev << " track " << i
                  << ": seed line does not cross the cylinder, exit cross-check skipped\n";
      }
      const TVector3 exitPos(seedExit.point.x, seedExit.point.y, seedExit.point.z);
      genfit::SharedPlanePtr exitPlane(new genfit::DetPlane(exitPos, seedDir));
      if (kBFieldZ == 0.0 && seedExit.pathLength >= 0.0)
      try {
        const double pathLength = rep->extrapolateToPlane(state, exitPlane);
        const TVector3 gfPos = rep->getPos(state);

        // Sanity checks: the GenFit extrapolation must land on our analytic
        // exit point of the seed line, which must lie on the cylinder surface
        // (lateral: r = R and |z| <= L; end cap: |z| = L and r <= R).
        const double rExit =
            std::sqrt(exitPos.X() * exitPos.X() + exitPos.Y() * exitPos.Y());
        const bool onLateral = std::abs(rExit - kCylinderRadius) < 1e-6 &&
                               std::abs(seedExit.point.z) <= kCylinderHalfLength + 1e-6;
        const bool onEndCap =
            std::abs(std::abs(seedExit.point.z) - kCylinderHalfLength) < 1e-6 &&
            rExit <= kCylinderRadius + 1e-6;
        if (!onLateral && !onEndCap) {
          std::cerr << "ERROR: exit point is not on the cylinder surface!\n";
          return EXIT_FAILURE;
        }
        if (std::abs(pathLength - seedExit.pathLength) > 1e-6 ||
            (gfPos - exitPos).Mag() > 1e-6) {
          std::cerr << "ERROR: GenFit extrapolation disagrees with the analytic exit point!\n";
          return EXIT_FAILURE;
        }
      } catch (genfit::Exception& e) {
        // A failed extrapolation must not kill the program: skip the track.
        std::cout << "event " << ev << " track " << i
                  << ": GenFit extrapolation failed (" << e.what() << "), skipped\n";
        continue;
      }

      // Fit the GenFit track (Runge-Kutta rep) to the smeared measurements.
      try {
        if (!fitTrackToMeasurements(gfTrack, measurements)) {
          std::cout << "event " << ev << " track " << i << ": fit did not converge\n";
          continue;
        }
        ++numFitsConverged;
        const genfit::FitStatus* status = gfTrack.getFitStatus();
        pValues.push_back(status->getPVal());

        // Per-track read-out plane: perpendicular to the fitted track at its
        // point of closest approach (POCA) to the Z (beam) axis. Only
        // reconstructed information is used. extrapolateToLine moves the
        // fitted state to the POCA and puts it on a plane perpendicular to
        // the track there; state.getPlane() is the read-out plane.
        // Keep the full MeasuredStateOnPlane — slicing to StateOnPlane would
        // drop the fitted covariance needed for the pulls.
        genfit::MeasuredStateOnPlane fittedAtPoca = gfTrack.getFittedState();
        bool hasReadoutPlane = true;
        try {
          rep->extrapolateToLine(fittedAtPoca, TVector3(0., 0., 0.),
                                 TVector3(0., 0., 1.)); // POCA to the Z axis
        } catch (genfit::Exception&) {
          hasReadoutPlane = false;
        }
        if (hasReadoutPlane) {
          const TVector3 poca = rep->getPos(fittedAtPoca);
          const TVector3 fdir0 = rep->getDir(fittedAtPoca);

          // Read-out plane: through the POCA (on the Z axis' closest approach)
          // and perpendicular to the fitted track. Note: extrapolateToLine
          // itself puts the state on a plane containing the Z axis, so we
          // build the perpendicular plane explicitly with the fitted
          // direction as its normal.
          const genfit::SharedPlanePtr readoutPlane(
              new genfit::DetPlane(poca, fdir0));

          // Store the fitted POCA data for the event's vertex fit: point,
          // plane axes, and the 3x3 position covariance at the read-out plane.
          const TMatrixDSym cov6 = rep->get6DCov(fittedAtPoca);
          TMatrixDSym cov3(3);
          for (int r = 0; r < 3; ++r)
            for (int c = 0; c < 3; ++c) cov3(r, c) = cov6(r, c);
          evPoints.push_back(poca);
          evU.push_back(readoutPlane->getU());
          evV.push_back(readoutPlane->getV());
          evCovs.push_back(cov3);

          // Does the fitted central line cross the finite cylinder? With the
          // fit uncertainty it might not — a valid outcome, not an error.
          // exitFromCylinder returns a negative path length then.
          const McTrack fittedLine{McPoint3D{poca.X(), poca.Y(), poca.Z()},
                                   McPoint3D{fdir0.X(), fdir0.Y(), fdir0.Z()}};
          const CylinderExit fittedExit = exitFromCylinder(fittedLine);

          // Residual and pulls at the read-out plane (reasoning in
          // residuals.h): residual = fitted position vs truth intersection
          // with the plane, projected on U/V; pull = residual / sigma_fit.
          const PlaneResidual res =
              residualAtPlane(fittedAtPoca, readoutPlane, t, rep);
          residualsU.push_back(res.u);
          residualsV.push_back(res.v);
          pullsU.push_back(
              pullAtPlane(fittedAtPoca, readoutPlane->getU(), res.u, rep));
          pullsV.push_back(
              pullAtPlane(fittedAtPoca, readoutPlane->getV(), res.v, rep));

          // Compare the fitted track with the truth at the true origin plane:
          // position and direction differences.
          genfit::MeasuredStateOnPlane fittedAtOrigin = gfTrack.getFittedState();
          genfit::SharedPlanePtr originPlane(
              new genfit::DetPlane(TVector3(t.origin.x, t.origin.y, t.origin.z),
                                   TVector3(t.direction.x, t.direction.y, t.direction.z)));
          rep->extrapolateToPlane(fittedAtOrigin, originPlane);
          const TVector3 fittedPos = rep->getPos(fittedAtOrigin);
          const TVector3 fittedDir = rep->getDir(fittedAtOrigin);
          const TVector3 truePos(t.origin.x, t.origin.y, t.origin.z);
          const TVector3 trueDir(t.direction.x, t.direction.y, t.direction.z);

          std::cout << "event " << ev << " track " << i << ": p " << t.momMag
                    << " GeV/c, hits " << hits.size()
                    << ", exit " << (exit.throughEndCap ? "endcap" : "lateral") << " "
                    << exit.pathLength << " cm, chi2/ndf " << status->getChi2() << "/"
                    << status->getNdf() << ", pVal " << status->getPVal()
                    << ", |dPos| " << (fittedPos - truePos).Mag() << " cm, dAngle "
                    << fittedDir.Angle(trueDir) * 180.0 / kPi << " deg";
          if (fittedExit.pathLength < 0.0) {
            ++numNoCylinderCrossing;
            std::cout << ", fitted track does NOT cross the cylinder";
          }
          std::cout << "\n";
        }
      } catch (genfit::Exception& e) {
        std::cout << "event " << ev << " track " << i << ": GenFit exception ("
                  << e.what() << ")\n";
      }
    }

    // Vertex fit for this event from the fitted tracks' POCA data
    // (see vertex.h; GFRave is not available in the current image). The
    // vertex residual/pull is taken with respect to the true vertex.
    if (!evPoints.empty()) {
      const VertexFitResult vtx = fitVertexSimple(evPoints, evU, evV, evCovs);
      if (vtx.valid) {
        ++numVertexFits;
        const TVector3 trueVertex(vertex.x, vertex.y, vertex.z);
        const TVector3 res = vtx.position - trueVertex;
        std::cout << "event " << ev << " vertex (" << nTracks << " tracks): fitted ("
                  << vtx.position.X() << ", " << vtx.position.Y() << ", "
                  << vtx.position.Z() << "), true (" << trueVertex.X() << ", "
                  << trueVertex.Y() << ", " << trueVertex.Z() << "), residual ("
                  << res.X() << ", " << res.Y() << ", " << res.Z() << ") cm";
        // Vertex pulls only for events with >= 2 tracks (for a single track
        // the vertex degenerates to the POCA, which is unstable along the
        // track direction, e.g. for tracks nearly parallel to the Z axis)
        // and only if the covariance diagonal is positive (guards against
        // numerically ill-conditioned fits).
        if (nTracks >= 2 && vtx.cov(0, 0) > 0.0 && vtx.cov(1, 1) > 0.0 &&
            vtx.cov(2, 2) > 0.0) {
          const double pullX = res.X() / std::sqrt(vtx.cov(0, 0));
          const double pullY = res.Y() / std::sqrt(vtx.cov(1, 1));
          const double pullZ = res.Z() / std::sqrt(vtx.cov(2, 2));
          vtxPullsX.push_back(pullX);
          vtxPullsY.push_back(pullY);
          vtxPullsZ.push_back(pullZ);
          std::cout << ", pulls (" << pullX << ", " << pullY << ", " << pullZ
                    << ")";
        }
        std::cout << "\n";
      }
    }
  }

  std::cout << "\nTracks total: " << numTracksTotal
            << ", fits converged: " << numFitsConverged << " / " << numTracksTotal
            << ", fitted tracks not crossing the cylinder: " << numNoCylinderCrossing
            << "\n";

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

  std::cout << "Residual U: mean " << hResU.GetMean() << " cm, RMS " << hResU.GetRMS()
            << " cm, entries " << hResU.GetEntries() << "\n"
            << "Residual V: mean " << hResV.GetMean() << " cm, RMS " << hResV.GetRMS()
            << " cm, entries " << hResV.GetEntries() << "\n"
            << "Pull U:     mean " << hPullU.GetMean() << ", RMS " << hPullU.GetRMS() << "\n"
            << "Pull V:     mean " << hPullV.GetMean() << ", RMS " << hPullV.GetRMS() << "\n"
            << "p-value:    mean " << pValMean << " (expect ~0.5 if flat)\n"
            << "Vertex fits: " << numVertexFits << " (pulls from events with >= 2 tracks: "
            << hVtxPullX.GetEntries() << "), vertex pull RMS (x/y/z): "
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

  // Visualize the tracks: straight segments cut off after kTrackLength cm,
  // hits as markers, and a wireframe of the cylindrical target. A second,
  // zoomed plot shows the target region where the tracks emerge and the
  // first hits lie.
  drawTracks(tracks, allHits, "tracks_cylinder");
  drawTracks(tracks, allHits, "tracks_cylinder_zoom", 12.0);
  std::cout << "Wrote visualization to tracks_cylinder.png / tracks_cylinder.pdf\n"
            << "and a zoomed view to tracks_cylinder_zoom.png / tracks_cylinder_zoom.pdf\n";

  return EXIT_SUCCESS;
}
