// Candidate GenFit unit tests: pure genfit::DetPlane algebra round-trips.
//
// These re-test GenFit's own DetPlane implementation (toLab / LabToPlane /
// straightLineToPlane and the lab-vs-plane coordinate distinction) — they
// belong in GenFit's unit test suite rather than in an example. They are kept
// here, clearly labeled, so they stay compilable and runnable; the example
// itself (detplane_uvw_xyz_test.cpp) keeps only the semantics snippet and the
// end-to-end fit.
//
// Run: ./GFDetPlaneUnitTests   (exit code 0 = all checks passed)

#include <DetPlane.h>
#include <TVector2.h>
#include <TVector3.h>
#include <TRandom3.h>

#include <cmath>
#include <iostream>
#include <string>

namespace {

constexpr double TOL = 1e-9;       // exact-arithmetic identities
constexpr double TOL_LOOSE = 1e-6; // tolerances for float round-trips

int nChecks = 0;
int nFailed = 0;

void checkClose(double got, double want, double tol, const std::string& what) {
    ++nChecks;
    if (std::abs(got - want) > tol) {
        ++nFailed;
        std::cout << "  FAIL: " << what << "  got " << got << ", want " << want
                  << " (tol " << tol << ")" << std::endl;
    }
}

void check(bool ok, const std::string& what) {
    ++nChecks;
    if (!ok) {
        ++nFailed;
        std::cout << "  FAIL: " << what << std::endl;
    }
}

// Round trips between lab and plane coordinates.
void testRoundTrips(TRandom3& rnd) {
    std::cout << "U1: toLab/LabToPlane round trips" << std::endl;
    genfit::DetPlane fixed(TVector3(0, 0, 0), TVector3(1, 0, 0), TVector3(0, 0, 1));
    genfit::DetPlane tilted(TVector3(2.0, -1.0, 0.5), TVector3(0.3, -1, 0.2).Unit());
    genfit::DetPlane* planes[] = {&fixed, &tilted};

    for (genfit::DetPlane* plane : planes) {
        const std::string lbl = plane == &fixed ? "fixed x-z" : "tilted";
        for (int i = 0; i < 1000; ++i) {
            // random lab point -> plane -> lab: projection onto the plane
            const TVector3 p(rnd.Uniform(-50, 50), rnd.Uniform(-50, 50), rnd.Uniform(-50, 50));
            const TVector2 uv = plane->LabToPlane(p);
            const TVector3 proj = plane->toLab(uv);
            checkClose((proj - p).Mag(), plane->distance(p), TOL_LOOSE,
                       lbl + ": toLab(LabToPlane(p)) is the projection of p (dist along W)");
            checkClose((proj - plane->getO()).Dot(plane->getNormal()), 0., TOL_LOOSE,
                       lbl + ": projection lies on the plane");
            // random plane coords -> lab -> plane: identity
            const TVector2 x(rnd.Uniform(-40, 40), rnd.Uniform(-40, 40));
            const TVector2 uv2 = plane->LabToPlane(plane->toLab(x));
            checkClose(uv2.X(), x.X(), TOL, lbl + ": LabToPlane(toLab(x)).X = x");
            checkClose(uv2.Y(), x.Y(), TOL, lbl + ": LabToPlane(toLab(x)).Y = y");
            // point known to be on the plane round-trips exactly
            const TVector3 q = plane->toLab(x);
            checkClose((plane->toLab(plane->LabToPlane(q)) - q).Mag(), 0., TOL,
                       lbl + ": toLab(LabToPlane(q)) = q for q on plane");
        }
    }
}

// Reaction point: toLab((p-O).U, (p-O).V) reproduces p for p on the plane; the
// variant that feeds lab components (Z, Y) into toLab() as if they were plane
// coordinates is wrong.
void testReactionPoint(TRandom3& rnd) {
    std::cout << "U2: reaction point = toLab((p-O).U, (p-O).V); lab components are not plane coords"
              << std::endl;
    genfit::DetPlane fixed(TVector3(0, 0, 0), TVector3(1, 0, 0), TVector3(0, 0, 1));
    const TVector3 dirs[] = {
        TVector3(0, -1, 0).Unit(), TVector3(0.3, -1, 0.2).Unit(), TVector3(1, 1, 0).Unit(),
        TVector3(1, 0, 0), TVector3(0, 0, 1), TVector3(0, -0.1, 0.99).Unit()
    };

    for (int mode = 0; mode < 2; ++mode) {
        const std::string lbl = mode == 0 ? "fixed x-z plane" : "per-plane (tilted)";
        double maxErrCorrect = 0., maxErrWrong = 0.;
        for (int i = 0; i < 1000; ++i) {
            genfit::DetPlane plane = mode == 0
                ? fixed
                : genfit::DetPlane(TVector3(rnd.Uniform(-5, 5), rnd.Uniform(-5, 5), rnd.Uniform(-5, 5)),
                                   dirs[i % 6]);
            const TVector3 p = plane.toLab(TVector2(rnd.Uniform(-40, 40), rnd.Uniform(-40, 40)));

            // correct: plane coords by projection, then toLab
            const double u = (p - plane.getO()).Dot(plane.getU());
            const double v = (p - plane.getO()).Dot(plane.getV());
            maxErrCorrect = std::max(maxErrCorrect, (plane.toLab(TVector2(u, v)) - p).Mag());
            // equivalence with the library call LabToPlane
            const TVector2 uvLib = plane.LabToPlane(p);
            maxErrCorrect =
                std::max(maxErrCorrect, std::abs(uvLib.X() - u) + std::abs(uvLib.Y() - v));

            // wrong: lab Z/Y fed to toLab as if they were plane coords
            const TVector3 wrong = plane.toLab(TVector2(p.Z(), p.Y()));
            maxErrWrong = std::max(maxErrWrong, (wrong - p).Mag());
        }
        check(maxErrCorrect < TOL, lbl + ": correct extraction exact (max err " +
              std::to_string(maxErrCorrect) + ")");
        std::cout << "  " << lbl << ": max |toLab(u,v) - p| = " << maxErrCorrect
                  << " (correct)  vs.  " << maxErrWrong << " cm (lab Z/Y fed to toLab)" << std::endl;
        check(maxErrWrong > 1.0, lbl + ": feeding lab Z/Y to toLab deviates by > 1 cm");
    }
}

// On the fixed x-z plane, u/v coincide with lab x/z.
void testFixedPlaneLabEquivalence(TRandom3& rnd) {
    std::cout << "U3: fixed x-z plane: u = lab x, v = lab z" << std::endl;
    genfit::DetPlane fixed(TVector3(0, 0, 0), TVector3(1, 0, 0), TVector3(0, 0, 1));
    for (int i = 0; i < 1000; ++i) {
        const TVector3 p(rnd.Uniform(-40, 40), 0.0, rnd.Uniform(-40, 40)); // on the plane (y=0)
        const TVector2 uv = fixed.LabToPlane(p);
        checkClose(uv.X(), p.X(), TOL, "u = x");
        checkClose(uv.Y(), p.Z(), TOL, "v = z");
    }
}

// straightLineToPlane vs. the manual straight-line/plane intersection formula.
void testMcTruthIntersection(TRandom3& rnd) {
    std::cout << "U4: straightLineToPlane vs. manual line/plane intersection" << std::endl;
    genfit::DetPlane fixed(TVector3(0, 0, 0), TVector3(1, 0, 0), TVector3(0, 0, 1));
    genfit::DetPlane tilted(TVector3(0.2, -0.1, 0.4), TVector3(0.3, -1, 0.2).Unit());
    genfit::DetPlane* planes[] = {&fixed, &tilted};

    for (genfit::DetPlane* plane : planes) {
        const std::string lbl = plane == &fixed ? "fixed x-z" : "tilted";
        for (int i = 0; i < 1000; ++i) {
            const TVector3 start(rnd.Uniform(-5, 5), rnd.Uniform(-5, 5), rnd.Uniform(-5, 5));
            TVector3 dir(rnd.Uniform(-1, 1), rnd.Uniform(-1, 1), rnd.Uniform(-1, 1));
            if (dir.Mag() < 1e-3) continue;
            dir = dir.Unit();
            const TVector3 N = plane->getNormal();
            if (std::abs(dir.Dot(N)) < 1e-6) continue; // line parallel to plane: skip

            // library call
            const TVector2 uvLib = plane->straightLineToPlane(start, dir);
            const TVector3 truePosLib = plane->toLab(uvLib);

            // manual formula: t = ((O-start).N) / (dir.N), pos = start + t*dir
            const double t = (plane->getO() - start).Dot(N) / dir.Dot(N);
            const TVector3 truePosManual = start + t * dir;

            checkClose((truePosLib - truePosManual).Mag(), 0., TOL_LOOSE,
                       lbl + ": straightLineToPlane == manual intersection");
            checkClose(plane->distance(truePosLib), 0., TOL_LOOSE, lbl + ": truePos on plane");
            checkClose((truePosLib - start).Cross(dir).Mag(), 0., TOL_LOOSE,
                       lbl + ": truePos on the line");

            // (truePos-O).U/V equals the library plane coords
            const double u = (truePosManual - plane->getO()).Dot(plane->getU());
            const double v = (truePosManual - plane->getO()).Dot(plane->getV());
            checkClose(u, uvLib.X(), TOL_LOOSE, lbl +": (truePos-O).U = straightLineToPlane.u");
            checkClose(v, uvLib.Y(), TOL_LOOSE, lbl +": (truePos-O).V = straightLineToPlane.v");
        }
    }
}

} // namespace

int main() {
    TRandom3 rnd(42); // fixed seed: reproducible

    testRoundTrips(rnd);
    testReactionPoint(rnd);
    testFixedPlaneLabEquivalence(rnd);
    testMcTruthIntersection(rnd);

    std::cout << "----------------------------------------" << std::endl;
    std::cout << nChecks - nFailed << " / " << nChecks << " checks passed" << std::endl;
    if (nFailed == 0) {
        std::cout << "ALL UNIT CHECKS PASSED" << std::endl;
        return 0;
    }
    std::cout << nFailed << " CHECKS FAILED" << std::endl;
    return 1;
}
