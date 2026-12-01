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
// a genfit::RKTrackRep). The forward exit point from the finite cylinder is
// computed analytically (exitFromCylinder) and cross-checked by extrapolating
// the GenFit state to a reference plane at that point. The track is then
// fitted to its (smeared) hits with a Kalman fitter.

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <random>
#include <vector>

#include <ConstField.h>
#include <DetPlane.h>
#include <Exception.h>
#include <FieldManager.h>
#include <MaterialEffects.h>
#include <MeasuredStateOnPlane.h>
#include <RKTrackRep.h>
#include <StateOnPlane.h>
#include <TGeoManager.h>
#include <TGeoMaterial.h>
#include <TGeoMaterialInterface.h>
#include <TGeoMedium.h>
#include <TGeoVolume.h>
#include <TVector3.h>

#include "cylindrical_geometry.h"
#include "fit_tracks.h"
#include "genfit_tracks.h"
#include "hits.h"
#include "plot_tracks.h"
#include "tracks.h"

int main() {
  // No magnetic field: tracks stay straight lines.
  genfit::FieldManager::getInstance()->init(new genfit::ConstField(0., 0., 0.));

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

  // Fixed random seed so the output is reproducible run by run.
  std::mt19937 rng(42);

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

  for (int ev = 0; ev < kNumEvents; ++ev) {
    const int nTracks = randomNumTracksPerEvent(rng);
    std::cout << "event " << ev << ": " << nTracks << " track(s)\n";

    for (int i = 0; i < nTracks; ++i) {
      const McTrack t = randomTrackInCylinder(rng);
      tracks.push_back(t);
      ++numTracksTotal;

      // Hits along the track, spaced by rand(0.5..1.5) cm up to kTrackLength.
      const std::vector<McHit> hits = makeHitsAlongTrack(t, kTrackLength, rng);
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

      // Convert to a GenFit track (charged pion hypothesis, 1 GeV/c; without
      // field and material this choice has no effect on the propagation).
      genfit::Track gfTrack = makeGenFitTrack(t);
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

      // Cross-check with GenFit: extrapolate the state to a reference plane at
      // the exit point (normal along the track direction) and compare.
      const TVector3 exitPos(exit.point.x, exit.point.y, exit.point.z);
      const TVector3 dir(t.direction.x, t.direction.y, t.direction.z);
      genfit::SharedPlanePtr exitPlane(new genfit::DetPlane(exitPos, dir));
      try {
        const double pathLength = rep->extrapolateToPlane(state, exitPlane);
        const TVector3 gfPos = rep->getPos(state);

        // Sanity checks: the GenFit extrapolation must land on our analytic
        // exit point, which must lie on the cylinder surface (lateral: r = R
        // and |z| <= L; end cap: |z| = L and r <= R).
        const double rExit =
            std::sqrt(exitPos.X() * exitPos.X() + exitPos.Y() * exitPos.Y());
        const bool onLateral = std::abs(rExit - kCylinderRadius) < 1e-6 &&
                               std::abs(exit.point.z) <= kCylinderHalfLength + 1e-6;
        const bool onEndCap =
            std::abs(std::abs(exit.point.z) - kCylinderHalfLength) < 1e-6 &&
            rExit <= kCylinderRadius + 1e-6;
        if (!onLateral && !onEndCap) {
          std::cerr << "ERROR: exit point is not on the cylinder surface!\n";
          return EXIT_FAILURE;
        }
        if (std::abs(pathLength - exit.pathLength) > 1e-6 ||
            (gfPos - exitPos).Mag() > 1e-6) {
          std::cerr << "ERROR: GenFit extrapolation disagrees with the analytic exit point!\n";
          return EXIT_FAILURE;
        }

        std::cout << "  track " << i << ":\n"
                  << "    origin    = (" << t.origin.x << ", " << t.origin.y << ", "
                  << t.origin.z << ")\n"
                  << "    direction = (" << t.direction.x << ", " << t.direction.y
                  << ", " << t.direction.z << ")\n"
                  << "    exit through "
                  << (exit.throughEndCap ? "end cap " : "lateral surface ")
                  << "after " << exit.pathLength << " cm, at (" << exit.point.x << ", "
                  << exit.point.y << ", " << exit.point.z << ")\n"
                  << "    hits along track: " << hits.size() << "\n";
      } catch (genfit::Exception& e) {
        // A failed extrapolation must not kill the program: skip the track.
        std::cout << "  track " << i << ": GenFit extrapolation failed ("
                  << e.what() << "), skipped\n";
      }

      // Fit the GenFit track (Runge-Kutta rep) to the smeared hits.
      try {
        if (!fitTrackToHits(gfTrack, hits, rng)) {
          std::cout << "    fit: did not converge\n";
          continue;
        }
        ++numFitsConverged;

        // Compare the fitted track with the Monte-Carlo truth: extrapolate the
        // fitted state back to a plane at the true origin and look at the
        // position and direction differences.
        const genfit::FitStatus* status = gfTrack.getFitStatus();
        genfit::StateOnPlane fittedAtOrigin = gfTrack.getFittedState();
        genfit::SharedPlanePtr originPlane(
            new genfit::DetPlane(TVector3(t.origin.x, t.origin.y, t.origin.z),
                                 TVector3(t.direction.x, t.direction.y, t.direction.z)));
        rep->extrapolateToPlane(fittedAtOrigin, originPlane);
        const TVector3 fittedPos = rep->getPos(fittedAtOrigin);
        const TVector3 fittedDir = rep->getDir(fittedAtOrigin);
        const TVector3 truePos(t.origin.x, t.origin.y, t.origin.z);
        const TVector3 trueDir(t.direction.x, t.direction.y, t.direction.z);

        std::cout << "    fit: chi2/ndf = " << status->getChi2() << " / "
                  << status->getNdf() << ", |dPos| at origin = "
                  << (fittedPos - truePos).Mag() << " cm, direction difference = "
                  << fittedDir.Angle(trueDir) * 180.0 / kPi << " deg\n";
      } catch (genfit::Exception& e) {
        std::cout << "    fit: GenFit exception (" << e.what() << ")\n";
      }
    }
  }

  std::cout << "\nTracks total: " << numTracksTotal
            << ", fits converged: " << numFitsConverged << " / " << numTracksTotal
            << "\n";

  // Visualize the tracks: straight segments cut off after kTrackLength cm,
  // hits as markers, and a wireframe of the cylindrical target. A second,
  // zoomed plot shows the target region where the tracks emerge and the
  // first hits lie.
  drawTracks(tracks, allHits, "tracks_cylinder");
  drawTracks(tracks, allHits, "tracks_cylinder_zoom", 12.0);
  std::cout << "\nWrote visualization to tracks_cylinder.png / tracks_cylinder.pdf\n"
            << "and a zoomed view to tracks_cylinder_zoom.png / tracks_cylinder_zoom.pdf\n";

  return EXIT_SUCCESS;
}
