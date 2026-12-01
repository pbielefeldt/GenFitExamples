// GFDetPlaneExample: lab X/Y/Z <-> U/V/W coordinates of genfit::DetPlane, and a
// small end-to-end fit comparing the two common read-out plane choices.
//
// A detector plane in GenFit2 is parameterized by an origin O and two
// plane-spanning unit vectors U and V (normal W = U x V). For detectors
// without fixed readout planes (e.g. TPCs) one uses either a fixed reference
// plane or a per-track plane at the point of closest approach (POCA) to the
// beam axis.
//
// genfit2 semantics (core/src/DetPlane.cc, RKTrackRep):
//   DetPlane(o, n):   u = n.Orthogonal(), v = n x u (both unit), w = n
//   LabToPlane(p)   = ((p-o).u, (p-o).v)     -- plane coords of a LAB point
//   toLab(x,y)      = o + x*u + y*v          -- lab point from plane coords
//   StateOnPlane::getPos() returns LAB x/y/z;
//   the plane coordinates of the 5D RK state (q/p, u', v', u, v) are
//   state[3], state[4], with variances cov(3,3), cov(4,4).
//
// The common pitfall: since getPos() returns LAB coordinates, feeding its
// components into toLab() as if they were plane coordinates mixes up the two
// frames. The snippet below documents the correct extraction.
//
// End-to-end: random straight "MC" tracks with smeared spacepoint hits are
// fitted with GenFit (Kalman, RKTrackRep), and the residual/pull against the
// truth is evaluated at the read-out plane in both plane modes:
//   fixed plane: DetPlane((0,0,0), (1,0,0), (0,0,1))  -- x-z plane
//   per-track:   extrapolateToLine(state, z axis); DetPlane(POCA, trackDir)
// Tracks with |truthDir . planeNormal| < kMinCosIncidence are skipped: at a
// fixed plane, near-parallel tracks are extrapolated over a huge lever arm
// and their residuals measure that geometry, not the fit (pulls stay at 1).
//
// Run: ./GFDetPlaneExample   (exit code 0 = all checks passed)
// The pure DetPlane algebra round-trips live in detplane_unit_tests.cpp
// (candidate GenFit unit tests, built but not part of the example's checks).

#include <DetPlane.h>
#include <SharedPlanePtr.h>
#include <StateOnPlane.h>
#include <MeasuredStateOnPlane.h>
#include <RKTrackRep.h>
#include <Track.h>
#include <TrackPoint.h>
#include <SpacepointMeasurement.h>
#include <KalmanFitterRefTrack.h>
#include <FieldManager.h>
#include <ConstField.h>
#include <MaterialEffects.h>
#include <TGeoMaterialInterface.h>
#include <Exception.h>

#include <TVector2.h>
#include <TVector3.h>
#include <TVectorD.h>
#include <TMatrixDSym.h>
#include <TH1D.h>
#include <TRandom3.h>
#include <TGeoManager.h>
#include <TGeoMaterial.h>
#include <TGeoMedium.h>
#include <TGeoVolume.h>

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

namespace {

constexpr double TOL_LOOSE = 1e-6; // after real genfit extrapolation
constexpr double SMEAR = 0.05;     // cm, hit position resolution
constexpr int N_POINTS = 15;       // hits per track
constexpr int N_RUNS = 2000;       // tracks per plane mode
// Incidence-angle cut: require |truthDir . planeNormal| >= kMinCosIncidence.
// Only the fixed-plane mode is affected (in POCA mode the plane is built
// perpendicular to the track, so |dir . n| = 1 by construction). A track
// nearly parallel to a fixed read-out plane is extrapolated over a very long
// lever arm to reach the plane, and the residual there is dominated by that
// lever arm, not by the fit quality — real geometry, not a fit error (the
// pulls stay at width 1, because the fitted covariance includes the same
// lever arm). Without the cut, the residual mean/RMS at a fixed plane would
// measure the tail of this geometry effect, not the reconstruction.
constexpr double kMinCosIncidence = 0.3;

int nChecks = 0;
int nFailed = 0;

void check(bool ok, const std::string& what) {
    ++nChecks;
    if (!ok) {
        ++nFailed;
        std::cout << "  FAIL: " << what << std::endl;
    }
}

void checkClose(double got, double want, double tol, const std::string& what) {
    ++nChecks;
    if (std::abs(got - want) > tol) {
        ++nFailed;
        std::cout << "  FAIL: " << what << "  got " << got << ", want " << want
                  << " (tol " << tol << ")" << std::endl;
    }
}

// ---------------------------------------------------------------------------
// DetPlane snippet: StateOnPlane::getPos() is lab XYZ; the plane coordinates
// of the 5D RK state are state[3]/state[4].
// ---------------------------------------------------------------------------
void testStateOnPlaneSemantics() {
    std::cout << "DetPlane semantics: getPos() is lab XYZ; state[3]/[4] are plane u/v"
              << std::endl;
    genfit::RKTrackRep rep(2212); // proton
    genfit::SharedPlanePtr plane(
        new genfit::DetPlane(TVector3(0.2, -0.1, 0.4), TVector3(0.3, -1, 0.2).Unit()));

    // 5D RK state: [0]=q/p, [1]=u', [2]=v', [3]=u, [4]=v
    TVectorD state5(5);
    state5[0] = 0.3;
    state5[1] = 0.0;
    state5[2] = 0.0;
    state5[3] = 12.3;  // u
    state5[4] = -7.8;  // v
    genfit::StateOnPlane state(state5, plane, &rep);

    const TVector3 pos = state.getPos(); // lab xyz
    checkClose((pos - plane->toLab(TVector2(12.3, -7.8))).Mag(), 0., TOL_LOOSE,
               "getPos() = toLab(u,v)  [LAB xyz]");
    checkClose((pos - plane->getO()).Dot(plane->getU()), 12.3, TOL_LOOSE,
               "(getPos()-O).U = u");
    checkClose((pos - plane->getO()).Dot(plane->getV()), -7.8, TOL_LOOSE,
               "(getPos()-O).V = v");
    checkClose(state.getState()[3], 12.3, 1e-12, "state[3] = u (plane coord)");
    checkClose(state.getState()[4], -7.8, 1e-12, "state[4] = v (plane coord)");
    // for a generic plane the lab components of getPos() are NOT the plane
    // coordinates — mixing them up is the pitfall
    check(std::abs(pos.Z() - 12.3) > 1e-3 || std::abs(pos.Y() + 7.8) > 1e-3,
          "lab Z/Y of getPos() differ from u/v (mixing them up is the pitfall)");
}

// ---------------------------------------------------------------------------
// End-to-end: MC truth track + smeared hits -> GenFit Kalman fit -> residual
// and pull at the read-out plane (fixed plane or per-track POCA plane).
// Residual/pull use the 5D plane state: u/v = state[3]/[4], variances
// cov(3,3)/cov(4,4); truth intersection via DetPlane::straightLineToPlane.
// ---------------------------------------------------------------------------
void testEndToEnd(TRandom3& rnd, bool pocaMode) {
    const std::string lbl =
        pocaMode ? "per-track POCA plane" : "fixed x-z plane";
    std::cout << "End-to-end fit, " << N_RUNS << " tracks, " << lbl << std::endl;

    TH1D hResU("hResU", "residual U / cm", 200, -0.5, 0.5);
    TH1D hResV("hResV", "residual V / cm", 200, -0.5, 0.5);
    TH1D hPullU("hPullU", "pull U", 100, -6, 6);
    TH1D hPullV("hPullV", "pull V", 100, -6, 6);
    int nUsed = 0, nFailedFits = 0, nSkipped = 0, nSkippedAngle = 0;

    for (int i = 0; i < N_RUNS; ++i) {
        // --- MC truth: straight line in lab X/Y/Z ---
        const TVector3 refStart(rnd.Uniform(-5, 5), rnd.Uniform(-5, 5), rnd.Uniform(-5, 5));
        TVector3 refDir(rnd.Uniform(-1, 1), rnd.Uniform(-1, 1), rnd.Uniform(-1, 1));
        if (refDir.Mag() < 1e-3) { ++nSkipped; continue; }
        refDir = refDir.Unit();
        const double mom = rnd.Uniform(0.5, 5.0); // GeV/c

        // --- hits: smeared spacepoints along the truth line ---
        std::vector<genfit::SpacepointMeasurement*> measurements;
        TVector3 firstHit, lastHit; // the SMEARED hit positions
        {
            double step = 0.0;
            for (int k = 0; k < N_POINTS; ++k) {
                step += rnd.Uniform(5.0, 15.0);
                const TVector3 pos = refStart + step * refDir;
                TVectorD xyz(3);
                xyz[0] = pos.X() + rnd.Gaus(0, SMEAR);
                xyz[1] = pos.Y() + rnd.Gaus(0, SMEAR);
                xyz[2] = pos.Z() + rnd.Gaus(0, SMEAR);
                if (k == 0) firstHit = TVector3(xyz[0], xyz[1], xyz[2]);
                if (k == N_POINTS - 1) lastHit = TVector3(xyz[0], xyz[1], xyz[2]);
                TMatrixDSym cov(3);
                cov.UnitMatrix();
                cov *= (SMEAR * SMEAR);
                measurements.push_back(
                    new genfit::SpacepointMeasurement(xyz, cov, 0, k, nullptr));
            }
        }

        // --- fit: straight-line seed through the first/last SMEARED hit
        //     (measurements only, never the truth), Kalman fitter ---
        auto* rep = new genfit::RKTrackRep(2212, +1);
        genfit::Track track(rep, firstHit, (lastHit - firstHit).Unit() * mom);
        TMatrixDSym covSeed(6);
        covSeed.UnitMatrix(); // loose: 1 cm, 1 (GeV/c)^2
        track.setCovSeed(covSeed);
        for (auto* m : measurements) {
            track.insertPoint(new genfit::TrackPoint(m, &track)); // track owns them
        }
        genfit::KalmanFitterRefTrack fitter;
        try {
            fitter.processTrack(&track);
        } catch (const genfit::Exception&) {
            ++nFailedFits;
            continue;
        }
        if (!track.getFitStatus()->isFitConverged()) { ++nFailedFits; continue; }

        // --- read-out plane: fixed x-z plane, or per-track POCA plane ---
        genfit::SharedPlanePtr readoutPlane;
        genfit::MeasuredStateOnPlane fitted = track.getFittedState();
        try {
            if (pocaMode) {
                rep->extrapolateToLine(fitted, TVector3(0., 0., 0.), TVector3(0., 0., 1.));
                // NB: extrapolateToLine leaves the state on a plane containing
                // the z axis, so build the POCA plane explicitly, normal =
                // fitted direction there
                readoutPlane = genfit::SharedPlanePtr(
                    new genfit::DetPlane(rep->getPos(fitted), rep->getDir(fitted)));
            } else {
                readoutPlane = genfit::SharedPlanePtr(
                    new genfit::DetPlane(TVector3(0, 0, 0), TVector3(1, 0, 0), TVector3(0, 0, 1)));
            }
            const double cosIncidence = std::abs(refDir.Dot(readoutPlane->getNormal()));
            if (cosIncidence < 1e-10) {
                ++nSkipped; // truth parallel to plane
                continue;
            }
            if (cosIncidence < kMinCosIncidence) {
                ++nSkippedAngle; // nearly parallel: long lever arm to the plane
                continue;
            }
            rep->extrapolateToPlane(fitted, readoutPlane);
        } catch (const genfit::Exception&) {
            ++nSkipped;
            continue;
        }

        // --- residual/pull at the plane in 5D plane coordinates ---
        const TVectorD& fstate = fitted.getState(); // (q/p, u', v', u, v)
        const TVector2 truthUV = readoutPlane->straightLineToPlane(refStart, refDir);
        const double resU = fstate[3] - truthUV.X();
        const double resV = fstate[4] - truthUV.Y();
        const double sigmaU = std::sqrt(fitted.getCov()(3, 3));
        const double sigmaV = std::sqrt(fitted.getCov()(4, 4));

        hResU.Fill(resU);
        hResV.Fill(resV);
        if (sigmaU > 0) hPullU.Fill(resU / sigmaU);
        if (sigmaV > 0) hPullV.Fill(resV / sigmaV);
        ++nUsed;
    }

    // statistical checks: residuals centered at 0, pulls ~ N(0,1). The
    // histogram ranges (±0.5 cm, ±6) are wider than the acceptance bands, and
    // the under/overflow counts are printed, so GetRMS()/GetMean() cannot
    // silently use a truncated distribution.
    const auto underOverflow = [](const TH1D& h) {
      return h.GetBinContent(0) + h.GetBinContent(h.GetNbinsX() + 1);
    };
    std::cout << "  " << lbl << ": " << nUsed << " tracks used, " << nFailedFits
              << " fits failed, " << nSkipped << " skipped, " << nSkippedAngle
              << " skipped by the |dir.n| >= " << kMinCosIncidence
              << " incidence cut, res U/V under+overflow "
              << underOverflow(hResU) << " / " << underOverflow(hResV)
              << ", pull U/V " << underOverflow(hPullU) << " / " << underOverflow(hPullV)
              << std::endl;
    std::cout << "    resU: mean = " << hResU.GetMean() << " +- " << hResU.GetMeanError()
              << " cm, rms = " << hResU.GetRMS() << " cm   resV: mean = " << hResV.GetMean()
              << " +- " << hResV.GetMeanError() << " cm, rms = " << hResV.GetRMS() << " cm"
              << std::endl;
    std::cout << "    pullU: mean = " << hPullU.GetMean() << " +- " << hPullU.GetMeanError()
              << ", rms = " << hPullU.GetRMS() << "   pullV: mean = " << hPullV.GetMean()
              << " +- " << hPullV.GetMeanError() << ", rms = " << hPullV.GetRMS() << std::endl;
    check(nUsed > N_RUNS / 2, lbl + ": enough tracks used");
    check(nFailedFits == 0, lbl + ": no failed fits");
    check(std::abs(hResU.GetMean()) < 4 * hResU.GetMeanError() &&
              std::abs(hResV.GetMean()) < 4 * hResV.GetMeanError(),
          lbl + ": residuals centered at 0");
    check(hResU.GetRMS() > 0.2 * SMEAR && hResU.GetRMS() < 5 * SMEAR &&
              hResV.GetRMS() > 0.2 * SMEAR && hResV.GetRMS() < 5 * SMEAR,
          lbl + ": residual rms in a sensible band around the hit resolution");
    check(std::abs(hPullU.GetMean()) < 0.1 && std::abs(hPullV.GetMean()) < 0.1,
          lbl + ": pull means ~ 0");
    // at N_RUNS = 2000 the statistical error of a pull RMS is ~1/sqrt(2N) =
    // 0.016, so [0.8, 1.2] is a ~12 sigma band — tight but safe
    check(hPullU.GetRMS() > 0.8 && hPullU.GetRMS() < 1.2 && hPullV.GetRMS() > 0.8 &&
              hPullV.GetRMS() < 1.2,
          lbl + ": pull rms ~ 1 (fitted covariance consistent)");
}

} // namespace

int main() {
    // GenFit needs an initialised field and material interface even for
    // straight-line propagation. B = 0 (tracks straight, q/p unconstrained —
    // p-values would not be flat, see CONTRIBUTING.md). Vacuum world for the
    // material interface (material effects ignored via setNoEffects).
    genfit::FieldManager::getInstance()->init(new genfit::ConstField(0., 0., 0.));
    TGeoManager* geom = new TGeoManager("geom", "vacuum world");
    TGeoMedium* vacuum =
        new TGeoMedium("vacuum", 1, new TGeoMaterial("vacuum", 0.0, 0.0, 0.0));
    TGeoVolume* top = geom->MakeBox("top", vacuum, 1000.0, 1000.0, 1000.0);
    geom->SetTopVolume(top);
    geom->CloseGeometry();
    genfit::MaterialEffects::getInstance()->init(new genfit::TGeoMaterialInterface());
    genfit::MaterialEffects::getInstance()->setNoEffects();

    TRandom3 rnd(42); // fixed seed: reproducible

    testStateOnPlaneSemantics();
    testEndToEnd(rnd, false); // fixed x-z readout plane
    testEndToEnd(rnd, true);  // per-track POCA plane

    std::cout << "----------------------------------------" << std::endl;
    std::cout << nChecks - nFailed << " / " << nChecks << " checks passed" << std::endl;
    if (nFailed == 0) {
        std::cout << "ALL TESTS PASSED" << std::endl;
        return 0;
    }
    std::cout << nFailed << " CHECKS FAILED" << std::endl;
    return 1;
}
