// GFDetPlaneExample: verification of the extraction of lab X/Y/Z coordinates
// from the U/V/W coordinate system of genfit::DetPlane.
//
// A detector plane in GenFit2 is parameterized by an origin O and two
// plane-spanning unit vectors U and V (normal W = U x V). This is the natural
// coordinate system for detectors without fixed readout planes, e.g. time
// projection chambers (TPCs), where one often uses either a fixed reference
// plane or a per-track plane at the point of closest approach (POCA) to the
// beam axis (cf. Höppner et al. 2010, Fabbietti et al. 2011, and the
// references in README.md).
//
// genfit2 semantics (core/src/DetPlane.cc, RKTrackRep::getState7):
//   DetPlane(o, n):   u = n.Orthogonal(), v = n x u (both unit), w = u x v = n
//   DetPlane(o,u,v):  plane spanned by u, v; normal w = u x v
//   LabToPlane(p)   = ((p-o).u, (p-o).v)     -- plane coords of a LAB point
//   toLab(x,y)      = o + x*u + y*v          -- lab point from plane coords
//   StateOnPlane::getPos() returns LAB x/y/z (state7[0..2] = o + u*U + v*V);
//   the plane coordinates of the 5D RK state are state[3], state[4].
//
// A common pitfall: since StateOnPlane::getPos() returns LAB coordinates,
// feeding its components (e.g. pos.Z(), pos.Y()) into toLab() as if they were
// plane coordinates mixes up the two frames and yields wrong lab points
// (off by tens of cm here). The tests below check the correct extraction
// toLab((p-o).U, (p-o).V) == p for points p on the plane, in both plane modes.
//
// The tests use the two common reference-plane choices:
//   fixed plane: DetPlane((0,0,0), (1,0,0), (0,0,1))  -- x-z plane, u = lab x, v = lab z
//   per-track:   extrapolateToLine(state, z axis); DetPlane(POCA, trackDir)
//
// T6 is end-to-end: random straight "MC" tracks in lab X/Y/Z are smeared,
// extrapolated in U/V/W onto the reference plane forming a StateOnPlane, and
// the residual/pull evaluation is carried out (residual as a lab X/Y/Z
// vector, projected on U/V; errors from the 6D covariance position block).
//
// Run: ./GFDetPlaneExample   (exit code 0 = all tests passed)

#include <DetPlane.h>
#include <SharedPlanePtr.h>
#include <StateOnPlane.h>
#include <MeasuredStateOnPlane.h>
#include <RKTrackRep.h>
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

#include <cmath>
#include <iostream>
#include <sstream>
#include <string>

namespace {

constexpr double TOL = 1e-9;        // exact-arithmetic identities
constexpr double TOL_LOOSE = 1e-6;  // after real genfit extrapolation
constexpr double SMEAR = 0.05;      // cm, position smearing of the "reconstruction"
constexpr double ANG_SMEAR = 0.01;  // rad, direction smearing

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
// T1: round trips between lab and plane coordinates
// ---------------------------------------------------------------------------
void testRoundTrips(TRandom3& rnd) {
    std::cout << "T1: toLab/LabToPlane round trips" << std::endl;
    genfit::DetPlane fixed(TVector3(0, 0, 0), TVector3(1, 0, 0), TVector3(0, 0, 1));
    genfit::DetPlane poca(TVector3(2.0, -1.0, 0.5), TVector3(0.3, -1, 0.2).Unit());
    genfit::DetPlane* planes[] = {&fixed, &poca};

    for (genfit::DetPlane* plane : planes) {
        const std::string lbl = plane == &fixed ? "fixed x-z" : "poca n=(0.3,-1,0.2)";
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

// ---------------------------------------------------------------------------
// T2: StateOnPlane::getPos() returns LAB x/y/z; plane coords are state[3]/[4]
//     (the distinction the correct U/V -> X/Y/Z extraction relies on)
// ---------------------------------------------------------------------------
void testStateOnPlane() {
    std::cout << "T2: StateOnPlane::getPos() is lab XYZ; state[3]/[4] are plane u/v" << std::endl;
    genfit::RKTrackRep rep(2212);   // proton
    genfit::SharedPlanePtr fixed(new genfit::DetPlane(TVector3(0, 0, 0), TVector3(1, 0, 0), TVector3(0, 0, 1)));
    genfit::SharedPlanePtr poca(new genfit::DetPlane(TVector3(0.2, -0.1, 0.4), TVector3(0.3, -1, 0.2).Unit()));

    for (genfit::SharedPlanePtr plane : {fixed, poca}) {
        const std::string lbl = plane == fixed ? "fixed x-z" : "poca";
        // 5D RK state: [0]=q/p, [1]=a_u, [2]=a_v, [3]=u, [4]=v
        TVectorD state5(5);
        state5[0] = 0.3;   // q/p
        state5[1] = 0.0;   // direction along W (perpendicular to plane)
        state5[2] = 0.0;
        state5[3] = 12.3;  // u
        state5[4] = -7.8;  // v
        genfit::StateOnPlane state(state5, plane, &rep);

        const TVector3 pos = state.getPos();   // -> rep.getPos(state) -> lab xyz
        const TVector3 want = plane->toLab(TVector2(12.3, -7.8));
        const std::string l2 = lbl + " ";
        checkClose((pos - want).Mag(), 0., TOL_LOOSE, l2 + "getPos() = toLab(u,v)  [LAB xyz]");
        checkClose((pos - plane->getO()).Dot(plane->getU()), 12.3, TOL_LOOSE, l2 + "(getPos()-O).U = u");
        checkClose((pos - plane->getO()).Dot(plane->getV()), -7.8, TOL_LOOSE, l2 + "(getPos()-O).V = v");
        checkClose(state.getState()[3], 12.3, TOL, l2 + "state[3] = u (plane coord)");
        checkClose(state.getState()[4], -7.8, TOL, l2 + "state[4] = v (plane coord)");
        // the lab components of getPos() are NOT plane coordinates in general:
        if (plane == poca)
            check(std::abs(pos.Z() - 12.3) > 1e-3 || std::abs(pos.Y() + 7.8) > 1e-3,
                  "poca: lab Z/Y of getPos() differ from u/v (mixing them up is the pitfall)");
    }
}

// ---------------------------------------------------------------------------
// T3: lab-point extraction: toLab((p-O).U, (p-O).V) vs. the incorrect
//     variant toLab(p.Z(), p.Y()) that mixes up the lab and plane frames
// ---------------------------------------------------------------------------
void testReactionPoint(TRandom3& rnd) {
    std::cout << "T3: reaction point = toLab((fittedPos-O).U, (fittedPos-O).V) reproduces fittedPos"
              << std::endl;
    genfit::DetPlane fixed(TVector3(0, 0, 0), TVector3(1, 0, 0), TVector3(0, 0, 1));
    const TVector3 dirs[] = {
        TVector3(0, -1, 0).Unit(), TVector3(0.3, -1, 0.2).Unit(), TVector3(1, 1, 0).Unit(),
        TVector3(1, 0, 0), TVector3(0, 0, 1), TVector3(0, -0.1, 0.99).Unit()
    };

    for (int mode = 0; mode < 2; ++mode) {
        const std::string lbl = mode == 0 ? "fixed x-z plane (non-poca)" : "per-track POCA planes";
        double maxErrFixed = 0., maxErrBuggy = 0.;
        for (int i = 0; i < 1000; ++i) {
            genfit::DetPlane plane = mode == 0
                ? fixed
                : genfit::DetPlane(TVector3(rnd.Uniform(-5, 5), rnd.Uniform(-5, 5), rnd.Uniform(-5, 5)),
                                   dirs[i % 6]);
            const TVector3 fittedPos = plane.toLab(TVector2(rnd.Uniform(-40, 40), rnd.Uniform(-40, 40)));

            // correct: plane coords by projection, then toLab
            const double fitted_u = (fittedPos - plane.getO()).Dot(plane.getU());
            const double fitted_v = (fittedPos - plane.getO()).Dot(plane.getV());
            const TVector3 reaction_point = plane.toLab(TVector2(fitted_u, fitted_v));
            maxErrFixed = std::max(maxErrFixed, (reaction_point - fittedPos).Mag());

            // equivalence with the library call LabToPlane
            const TVector2 uvLib = plane.LabToPlane(fittedPos);
            maxErrFixed = std::max(maxErrFixed, std::abs(uvLib.X() - fitted_u) + std::abs(uvLib.Y() - fitted_v));

            // incorrect: lab Z/Y fed to toLab as if they were plane coords
            const TVector3 reaction_point_buggy = plane.toLab(TVector2(fittedPos.Z(), fittedPos.Y()));
            maxErrBuggy = std::max(maxErrBuggy, (reaction_point_buggy - fittedPos).Mag());
        }
        check(maxErrFixed < TOL, lbl + ": fixed path exact (max err " + std::to_string(maxErrFixed) + ")");
        std::cout << "  " << lbl << ": max |reaction_point - fittedPos| = " << maxErrFixed
                  << " (correct)  vs.  " << maxErrBuggy << " cm (incorrect toLab(Z,Y))" << std::endl;
        // the incorrect path deviates in BOTH plane modes
        check(maxErrBuggy > 1.0, lbl + ": incorrect toLab(Z,Y) deviates by > 1 cm");
    }
}

// ---------------------------------------------------------------------------
// T4: 2021-mode equivalence: on the fixed x-z plane, u/v coincide with lab x/z
// ---------------------------------------------------------------------------
void testFixedPlaneLabEquivalence(TRandom3& rnd) {
    std::cout << "T4: fixed x-z plane: u = lab x, v = lab z (state[3]/[4] = lab x/z there)"
              << std::endl;
    genfit::DetPlane fixed(TVector3(0, 0, 0), TVector3(1, 0, 0), TVector3(0, 0, 1));
    for (int i = 0; i < 1000; ++i) {
        const TVector3 p(rnd.Uniform(-40, 40), 0.0, rnd.Uniform(-40, 40));   // on the plane (y=0)
        const TVector2 uv = fixed.LabToPlane(p);
        checkClose(uv.X(), p.X(), TOL, "u = x");
        checkClose(uv.Y(), p.Z(), TOL, "v = z");
    }
}

// ---------------------------------------------------------------------------
// T5: MC-truth intersection (straightLineToPlane) vs. the standard manual
//     straight-line/plane intersection formula, and the u/v extraction
// ---------------------------------------------------------------------------
void testMcTruth(TRandom3& rnd) {
    std::cout << "T5: MC truth position on the plane: straightLineToPlane vs. manual formula" << std::endl;
    genfit::DetPlane fixed(TVector3(0, 0, 0), TVector3(1, 0, 0), TVector3(0, 0, 1));
    genfit::DetPlane poca(TVector3(0.2, -0.1, 0.4), TVector3(0.3, -1, 0.2).Unit());
    genfit::DetPlane* planes[] = {&fixed, &poca};

    for (genfit::DetPlane* plane : planes) {
        const std::string lbl = plane == &fixed ? "fixed x-z" : "poca";
        for (int i = 0; i < 1000; ++i) {
            const TVector3 refStart(rnd.Uniform(-5, 5), rnd.Uniform(-5, 5), rnd.Uniform(-5, 5));
            TVector3 refDir(rnd.Uniform(-1, 1), rnd.Uniform(-1, 1), rnd.Uniform(-1, 1));
            if (refDir.Mag() < 1e-3) continue;
            refDir = refDir.Unit();
            const TVector3 N = plane->getNormal();
            if (std::abs(refDir.Dot(N)) < 1e-6) continue;   // line parallel to plane: skip

            // library call
            const TVector2 uvLib = plane->straightLineToPlane(refStart, refDir);
            const TVector3 truePosLib = plane->toLab(uvLib);

            // standard manual formula: t = ((O-start).N) / (dir.N), pos = start + t*dir
            const double t = (plane->getO() - refStart).Dot(N) / refDir.Dot(N);
            const TVector3 truePosManual = refStart + t * refDir;

            checkClose((truePosLib - truePosManual).Mag(), 0., TOL_LOOSE,
                       lbl + ": straightLineToPlane == manual intersection");
            checkClose(plane->distance(truePosLib), 0., TOL_LOOSE, lbl + ": truePos on plane");
            checkClose((truePosLib - refStart).Cross(refDir).Mag(), 0., TOL_LOOSE,
                       lbl + ": truePos on the MC line");

            // u/v extraction (truePos-O).U/V equals the library plane coords
            const double mc_u = (truePosManual - plane->getO()).Dot(plane->getU());
            const double mc_v = (truePosManual - plane->getO()).Dot(plane->getV());
            checkClose(mc_u, uvLib.X(), TOL_LOOSE, lbl + ": mc_u = (truePos-O).U = straightLineToPlane.u");
            checkClose(mc_v, uvLib.Y(), TOL_LOOSE, lbl + ": mc_v = (truePos-O).V = straightLineToPlane.v");
        }
    }
}

// ---------------------------------------------------------------------------
// T6: end-to-end.
//     Random straight "MC" tracks in lab X/Y/Z; the "reconstruction" is a
//     smeared seed state which genfit extrapolates in U/V/W onto the readout
//     plane, forming a StateOnPlane there. Then the QA chain is evaluated:
//     fittedPos = state.getPos() (lab), fitted_u/v = (fittedPos-O).U/V,
//     reaction_point = toLab(fitted_u/v), MC intersection truePosInPlane,
//     residual in lab XYZ projected on U/V, pulls from the 6D cov.
// ---------------------------------------------------------------------------
void testEndToEnd(TRandom3& rnd, bool pocaMode, int nTracks) {
    const std::string lbl = pocaMode ? "poca (per-track plane at POCA with z axis)"
                                     : "non-poca (fixed x-z plane)";
    std::cout << "T6: end-to-end, " << nTracks << " tracks, " << lbl << std::endl;

    genfit::RKTrackRep rep(2212);   // proton
    TH1D hResU("hResU", "residual U / cm", 200, -5 * SMEAR, 5 * SMEAR);
    TH1D hResV("hResV", "residual V / cm", 200, -5 * SMEAR, 5 * SMEAR);
    TH1D hPullU("hPullU", "pull U", 100, -10, 10);
    TH1D hPullV("hPullV", "pull V", 100, -10, 10);
    int nUsed = 0, nSkipped = 0;

    for (int i = 0; i < nTracks; ++i) {
        // --- MC truth: straight line in lab X/Y/Z ---
        const TVector3 refStart(rnd.Uniform(-5, 5), rnd.Uniform(-5, 5), rnd.Uniform(-5, 5));
        TVector3 refDir(rnd.Uniform(-1, 1), rnd.Uniform(-1, 1), rnd.Uniform(-1, 1));
        if (refDir.Mag() < 1e-3) { ++nSkipped; continue; }
        refDir = refDir.Unit();
        const double mom = rnd.Uniform(0.5, 5.0);   // GeV/c

        // --- "reconstruction": smeared seed state (lab pos/mom + 6D cov) ---
        const TVector3 fitStart = refStart + TVector3(rnd.Gaus(0, SMEAR), rnd.Gaus(0, SMEAR), rnd.Gaus(0, SMEAR));
        TVector3 fitDir = refDir + TVector3(rnd.Gaus(0, ANG_SMEAR), rnd.Gaus(0, ANG_SMEAR), rnd.Gaus(0, ANG_SMEAR));
        if (fitDir.Mag() < 1e-3) { ++nSkipped; continue; }
        fitDir = fitDir.Unit();
        TMatrixDSym cov6(6);
        cov6.UnitMatrix();
        for (int k = 0; k < 3; ++k) cov6(k, k) = SMEAR * SMEAR;          // position block
        for (int k = 3; k < 6; ++k) cov6(k, k) = ANG_SMEAR * ANG_SMEAR;  // momentum block
        genfit::MeasuredStateOnPlane fittedState(&rep);
        rep.setPosMomCov(fittedState, fitStart, mom * fitDir, cov6);

        // --- reference plane: fixed x-z plane, or per-track POCA plane ---
        genfit::SharedPlanePtr readoutPlane;
        try {
            if (pocaMode) {
                rep.extrapolateToLine(fittedState, TVector3(0., 0., 0.), TVector3(0., 0., 1.));
                const TVector3 fittedPOCA = fittedState.getPos();
                const TVector3 fittedPDir = fittedState.getDir();
                readoutPlane = genfit::SharedPlanePtr(new genfit::DetPlane(fittedPOCA, fittedPDir));
            } else {
                readoutPlane = genfit::SharedPlanePtr(
                    new genfit::DetPlane(TVector3(0, 0, 0), TVector3(1, 0, 0), TVector3(0, 0, 1)));
            }
            // track parallel to plane: skip
            if (std::abs(refDir.Dot(readoutPlane->getNormal())) < 1e-10) { ++nSkipped; continue; }
            rep.extrapolateToPlane(fittedState, readoutPlane);
        } catch (genfit::Exception& e) {
            ++nSkipped;
            continue;
        }

        // --- evaluation chain: fitted position, MC intersection, residual, pulls ---
        const genfit::SharedPlanePtr plane = fittedState.getPlane();
        const TVector3 readoutU = plane->getU().Unit();
        const TVector3 readoutV = plane->getV().Unit();
        const TVector3 planeOrigin = plane->getO();
        const TVector3 planeNormal = plane->getNormal();

        const TVector3 fittedPos = fittedState.getPos();               // LAB xyz
        const double fitted_u = (fittedPos - planeOrigin).Dot(readoutU);
        const double fitted_v = (fittedPos - planeOrigin).Dot(readoutV);
        const TVector3 reaction_point = plane->toLab(TVector2(fitted_u, fitted_v));

        // state plane coords must agree with the projection of getPos()
        checkClose(fittedState.getState()[3], fitted_u, TOL_LOOSE,
                   lbl + ": state[3] = (getPos()-O).U");
        checkClose(fittedState.getState()[4], fitted_v, TOL_LOOSE,
                   lbl + ": state[4] = (getPos()-O).V");
        // reaction point round trip
        checkClose((reaction_point - fittedPos).Mag(), 0., TOL_LOOSE,
                   lbl + ": toLab((fittedPos-O).U/V) = fittedPos");

        // MC truth intersection on the plane (manual straight-line/plane formula)
        const double intersectionParam =
            (planeOrigin - refStart).Dot(planeNormal) / refDir.Dot(planeNormal);
        const TVector3 truePosInPlane = refStart + intersectionParam * refDir;
        checkClose((truePosInPlane - plane->toLab(plane->straightLineToPlane(refStart, refDir))).Mag(),
                   0., TOL_LOOSE, lbl + ": manual MC intersection = straightLineToPlane");

        // mc_u/mc_v
        const double mc_u = (truePosInPlane - planeOrigin).Dot(readoutU);
        const double mc_v = (truePosInPlane - planeOrigin).Dot(readoutV);
        checkClose(mc_u, plane->LabToPlane(truePosInPlane).X(), TOL_LOOSE, lbl + ": mc_u = LabToPlane(truePos).X");
        checkClose(mc_v, plane->LabToPlane(truePosInPlane).Y(), TOL_LOOSE, lbl + ": mc_v = LabToPlane(truePos).Y");

        // residual: difference of the two LAB points (X/Y/Z), projected on U/V
        const TVector3 resVec = fittedPos - truePosInPlane;            // lab XYZ residual
        checkClose(resVec.Dot(planeNormal), 0., TOL_LOOSE, lbl + ": residual lies in the plane");
        const double res_u = resVec.Dot(readoutU);
        const double res_v = resVec.Dot(readoutV);
        checkClose(res_u * res_u + res_v * res_v, resVec.Mag2(), 1e-12,
                   lbl + ": |resVec|^2 = res_u^2 + res_v^2 (resVec in plane)");

        // errors: 3x3 position block of the 6D cov, projected on U/V
        const TMatrixDSym& cov6f = fittedState.get6DCov();
        TMatrixDSym posCov(3);
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b)
                posCov(a, b) = cov6f(a, b);
        TVectorD uvec(3); uvec[0] = readoutU.X(); uvec[1] = readoutU.Y(); uvec[2] = readoutU.Z();
        TVectorD vvec(3); vvec[0] = readoutV.X(); vvec[1] = readoutV.Y(); vvec[2] = readoutV.Z();
        const double fitted_dx = std::sqrt(uvec * (posCov * uvec));
        const double fitted_dz = std::sqrt(vvec * (posCov * vvec));

        hResU.Fill(res_u);
        hResV.Fill(res_v);
        if (fitted_dx > 0) hPullU.Fill(res_u / fitted_dx);
        if (fitted_dz > 0) hPullV.Fill(res_v / fitted_dz);
        ++nUsed;
    }

    // statistical end-to-end checks: residuals centered at 0, pulls ~ N(0,1)
    std::cout << "  " << lbl << ": " << nUsed << " tracks used (" << nSkipped << " skipped)" << std::endl;
    std::cout << "    resU: mean = " << hResU.GetMean() << " cm, rms = " << hResU.GetRMS() << " cm"
              << "   resV: mean = " << hResV.GetMean() << " cm, rms = " << hResV.GetRMS() << " cm"
              << std::endl;
    std::cout << "    pullU: mean = " << hPullU.GetMean() << ", sigma = " << hPullU.GetRMS()
              << "   pullV: mean = " << hPullV.GetMean() << ", sigma = " << hPullV.GetRMS()
              << std::endl;
    check(nUsed > nTracks / 2, lbl + ": enough tracks used");
    check(std::abs(hResU.GetMean()) < 0.02 && std::abs(hResV.GetMean()) < 0.02,
          lbl + ": residuals centered at 0 (smear " + std::to_string(SMEAR) + " cm)");
    check(hResU.GetRMS() > 0.2 * SMEAR && hResU.GetRMS() < 5 * SMEAR, lbl + ": resU rms ~ SMEAR");
    check(hResV.GetRMS() > 0.2 * SMEAR && hResV.GetRMS() < 5 * SMEAR, lbl + ": resV rms ~ SMEAR");
    check(std::abs(hPullU.GetMean()) < 0.2 && std::abs(hPullV.GetMean()) < 0.2,
          lbl + ": pull means ~ 0");
    check(hPullU.GetRMS() > 0.3 && hPullU.GetRMS() < 3.0, lbl + ": pullU sigma ~ 1");
    check(hPullV.GetRMS() > 0.3 && hPullV.GetRMS() < 3.0, lbl + ": pullV sigma ~ 1");
}

} // namespace

int main() {
    // genfit needs a field and material effects even for straight-line extrapolation
    genfit::FieldManager::getInstance()->init(new genfit::ConstField(0., 0., 0.));
    genfit::MaterialEffects::getInstance()->init(new genfit::TGeoMaterialInterface());
    genfit::MaterialEffects::getInstance()->setNoEffects();

    TRandom3 rnd(42);

    testRoundTrips(rnd);
    testStateOnPlane();
    testReactionPoint(rnd);
    testFixedPlaneLabEquivalence(rnd);
    testMcTruth(rnd);
    testEndToEnd(rnd, false, 1000);   // non-poca: fixed x-z readout plane
    testEndToEnd(rnd, true, 1000);    // poca: per-track plane at POCA with the beam (z) axis

    std::cout << "----------------------------------------" << std::endl;
    std::cout << nChecks - nFailed << " / " << nChecks << " checks passed" << std::endl;
    if (nFailed == 0) {
        std::cout << "ALL TESTS PASSED" << std::endl;
        return 0;
    }
    std::cout << nFailed << " CHECKS FAILED" << std::endl;
    return 1;
}
