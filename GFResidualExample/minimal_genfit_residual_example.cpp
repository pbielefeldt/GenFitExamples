#include <Track.h>
#include <TrackPoint.h>
#include <SpacepointMeasurement.h>
#include <DetPlane.h>
#include <RKTrackRep.h>
#include <KalmanFitterRefTrack.h>
#include <FieldManager.h>
#include <ConstField.h>
#include <MaterialEffects.h>
#include <TGeoMaterialInterface.h>
#include <Exception.h>

#include <TROOT.h>
#include <TH1D.h>
#include <TCanvas.h>
#include <TFile.h>
#include <TF1.h>
#include <TRandom3.h>
#include <TVector3.h>
#include <TMatrixDSym.h>
#include <TStyle.h>
#include <TGeoManager.h>
#include <TGeoMaterial.h>
#include <TGeoMedium.h>
#include <TGeoVolume.h>

#include <cmath>
#include <iostream>
#include <string>
#include <vector>
#include <memory>

// === Global constants ===
constexpr double SMEAR = .5;
constexpr int N_POINTS = 15;
constexpr int N_RUNS = 2000;


// === Main part ===
// Function that runs the fit once and fills the histograms
void run_one_fit(
    TRandom3& rnd,
    TH1D* hResU,
    TH1D* hResV,
    TH1D* hSigmaU,
    TH1D* hSigmaV,
    TH1D* hPullU,
    TH1D* hPullV,
    TH1D* hPValue,
    TH1D* hChi2,
    TH1D* hNDF,
    TH1D* hChi2NDF,
    int& n_failed
) {
    //--- Generate reference track ---//
    // Random reference direction and start point. NOTE: each component of
    // the direction is drawn from Uniform(5, 10), so directions are confined
    // to a narrow cone around (1,1,1). U and V of the read-out plane are
    // statistically identical because the smearing is isotropic, not because
    // of the cone.
    const TVector3 refDir(
        TVector3(rnd.Uniform(5, 10), rnd.Uniform(5, 10), rnd.Uniform(5, 10)).Unit());
    const TVector3 refStart(0, 0, 5);

    // Generate noisy measurements along the track
    std::vector<TVector3> refPoints;
    std::vector<TVector3> measPoints;
    double step = 0.0;
    for (int i = 0; i < N_POINTS; ++i) {
        step += rnd.Uniform(5.0, 15.0);
        TVector3 pos = refStart + step * refDir;
        refPoints.push_back(pos); // reference position for detector plane
        TVector3 meas(rnd.Gaus(pos.X(), SMEAR), rnd.Gaus(pos.Y(), SMEAR), rnd.Gaus(pos.Z(), SMEAR));
        measPoints.push_back(meas); // actual measurement, smeared
    }

    // Create the track rep and the track (use default constructor)
    auto* rep = new genfit::RKTrackRep(13); // muon
    genfit::Track track;
    track.addTrackRep(rep);

    // Fill track with TrackPoints/SpacepointMeasurements
    for (size_t i = 0; i < measPoints.size(); ++i) {
        TVectorD xyz(3);
        xyz[0] = measPoints.at(i).X();
        xyz[1] = measPoints.at(i).Y();
        xyz[2] = measPoints.at(i).Z();

        TMatrixDSym cov(3);
        cov.UnitMatrix();
        cov *= (SMEAR*SMEAR);

        // Create SpacepointMeasurement
        auto* meas = new genfit::SpacepointMeasurement(xyz, cov, 0, i, nullptr);

        track.insertPoint(new genfit::TrackPoint(meas, &track));
    }

    //--- Track Fitting ---//
    // Set initial seed state (position, momentum)
    TVectorD seedState(6);
    seedState[0] = refStart.X();
    seedState[1] = refStart.Y();
    seedState[2] = refStart.Z();
    seedState[3] = refDir.X();
    seedState[4] = refDir.Y();
    seedState[5] = refDir.Z();
    TMatrixDSym seedCov(6);
    seedCov.UnitMatrix();
    seedCov *= (SMEAR*SMEAR);

    track.setStateSeed(seedState);
    track.setCovSeed(seedCov);

    // Run the fit
    genfit::KalmanFitterRefTrack fitter;
    try {
        fitter.processTrack(&track);
        auto* fitStatus = track.getFitStatus(rep);
        if (!fitStatus || !fitStatus->isFitConverged()) {
            n_failed++;
            return;
        }
    } catch (const genfit::Exception& e) {
        n_failed++;
        return;
    }
    // (chi2/ndf histograms are filled below, only for tracks that also pass
    // the extrapolation — a track dropped here is counted in n_failed.)

    //--- Readout on Reference Plane ---//
    // Get first and last measured points from the track
    auto* firstTrackPoint = track.getPoint(0);
    auto* lastTrackPoint = track.getPoint(track.getNumPoints() - 1);

    const genfit::AbsMeasurement* firstMeas = firstTrackPoint->getRawMeasurement();
    const genfit::AbsMeasurement* lastMeas = lastTrackPoint->getRawMeasurement();
    TVectorD coordsFirst = firstMeas->getRawHitCoords();
    TVectorD coordsLast = lastMeas->getRawHitCoords();
    TVector3 firstPoint(coordsFirst[0], coordsFirst[1], coordsFirst[2]);
    TVector3 lastPoint(coordsLast[0], coordsLast[1], coordsLast[2]);

    // Read-out plane: origin at the FIRST SMEARED MEASUREMENT (not at the
    // first MC truth point), normal along first->last smeared point.
    TVector3 planeOrigin = firstPoint;
    TVector3 planeNormal = (lastPoint - firstPoint).Unit();
    // Explicit U/V frame, independent of the hit noise: U = n x z, V = n x U
    // (right-handed with the normal; V is already unit length because
    // n ⟂ U). The two-argument DetPlane(o, n) constructor would orient U/V
    // via n.Orthogonal(), which switches on the smallest component of the
    // *smeared* normal — the first hit's noise then picks the V direction
    // while also pulling the fit, producing a small residual-V bias
    // (~ -0.007 cm at 50k tracks). Building the frame by hand removes it.
    // (Directions here stay away from the z axis, so n x z is never ~0.)
    const TVector3 zAxis(0., 0., 1.);
    TVector3 planeU = planeNormal.Cross(zAxis).Unit();
    TVector3 planeV = planeNormal.Cross(planeU);
    auto plane = std::make_shared<genfit::DetPlane>(planeOrigin, planeU, planeV);

    // Extrapolate fitted state to this plane (stopAtBoundary=false, the
    // default — there is no material here). A failed extrapolation is
    // counted, not silently dropped.
    auto* fittedRep = track.getCardinalRep();
    auto state = track.getFittedState(0); // MeasuredStateOnPlane, keeps the covariance
    try {
        fittedRep->extrapolateToPlane(state, plane);
    } catch (const genfit::Exception& e) {
        n_failed++;
        return;
    }
    auto* fitStatus = track.getFitStatus(fittedRep);
    const double pValue = fitStatus->getPVal();

    // Store GenFit fit quality parameters in histograms (only now that the
    // track passed the extrapolation).
    hChi2->Fill(fitStatus->getChi2());
    hNDF->Fill(fitStatus->getNdf());
    if (fitStatus->getNdf() > 0) {
        hChi2NDF->Fill(fitStatus->getChi2() / fitStatus->getNdf());
    }

    //--- Calculation of Residuals and Pulls ---//
    // In GenFit's 5D plane state (q/p, u', v', u, v) the plane coordinates
    // are entries 3 (u) and 4 (v). The truth line's intersection with the
    // plane in plane coordinates comes from DetPlane::straightLineToPlane.
    // residual = fitted - truth (NOT fitted - measured).
    const TVectorD& fstate = state.getState();
    const TVector2 truthUV = plane->straightLineToPlane(refStart, refDir);
    const double resU = fstate[3] - truthUV.X();
    const double resV = fstate[4] - truthUV.Y();

    // Fitted uncertainties in the plane coordinates: cov(3,3) and cov(4,4)
    // of the 5D covariance (identical to projecting the 6D position block
    // onto the plane's U/V axes, but the GenFit-native form).
    const double sigmaU = std::sqrt(state.getCov()(3, 3));
    const double sigmaV = std::sqrt(state.getCov()(4, 4));

    // pull = residual / sigma_fit: how consistent the fitted position is
    // with the truth, in units of the fitted uncertainty. Expect mean 0,
    // width 1 — and the width does NOT change with SMEAR, because the
    // covariance scales with the smearing too.
    const double pullU = resU / sigmaU;
    const double pullV = resV / sigmaV;

    hPValue->Fill(pValue);
    hResU->Fill(resU);
    hResV->Fill(resV);
    hSigmaU->Fill(sigmaU);
    hSigmaV->Fill(sigmaV);
    hPullU->Fill(pullU);
    hPullV->Fill(pullV);
}

int main() {
    // Initialize GenFit global services only once. B = 0: tracks are straight
    // lines and q/p is unconstrained by the hits — GenFit still reports
    // NDF = 2*N - 5, but chi2 really has 2*N - 4 degrees of freedom, so the
    // p-value distribution is NOT flat (mean < 0.5). Expected effect, see
    // CONTRIBUTING.md.
    genfit::FieldManager::getInstance()->init(new genfit::ConstField(0., 0., 0.));
    // Vacuum world for the material interface (we ignore material effects
    // via setNoEffects, but the interface must be initialised with a
    // geometry — a trivial vacuum TGeoManager, closed before use).
    TGeoManager* geom = new TGeoManager("geom", "vacuum world");
    TGeoMedium* vacuum =
        new TGeoMedium("vacuum", 1, new TGeoMaterial("vacuum", 0.0, 0.0, 0.0));
    TGeoVolume* top = geom->MakeBox("top", vacuum, 1000.0, 1000.0, 1000.0);
    geom->SetTopVolume(top);
    geom->CloseGeometry();
    genfit::MaterialEffects::getInstance()->init(new genfit::TGeoMaterialInterface());
    genfit::MaterialEffects::getInstance()->setNoEffects();

    TRandom3 rnd(42); // fixed seed: reproducible runs (TRandom3(0) would seed randomly)

    // Histograms for GenFit fit quality and output distributions
    TH1D* hResU    = new TH1D("hResU",    "Residuals U", 100, -3*SMEAR, 3*SMEAR);
    TH1D* hResV    = new TH1D("hResV",    "Residuals V", 100, -3*SMEAR, 3*SMEAR);
    TH1D* hSigmaU  = new TH1D("hSigmaU",  "Fit Sigma U", 100, 0, 2*SMEAR);
    TH1D* hSigmaV  = new TH1D("hSigmaV",  "Fit Sigma V", 100, 0, 2*SMEAR);
    TH1D* hPullU   = new TH1D("hPullU",   "Pulls U",     100, -10, 10);
    TH1D* hPullV   = new TH1D("hPullV",   "Pulls V",     100, -10, 10);
    TH1D* hPValue  = new TH1D("hPValue",  "P-Value",     100, 0, 1);
    TH1D* hChi2    = new TH1D("hChi2",    "Chi2",        100, 0, 100);
    TH1D* hNDF     = new TH1D("hNDF",     "NDF",         100, 0, 50);
    TH1D* hChi2NDF = new TH1D("hChi2NDF", "Chi2/NDF",    100, 0, 10);

    int n_failed = 0;

    // --- Main loop ---
    for (int i = 0; i < N_RUNS; ++i) {
        run_one_fit(rnd, hResU, hResV, hSigmaU, hSigmaV, hPullU, hPullV, hPValue, hChi2, hNDF, hChi2NDF, n_failed);
    }

    gROOT->SetBatch(kTRUE); // no GUI
    gStyle->SetOptFit(1); // Show fit parameters in stats box
    gStyle->SetFitFormat(".3g"); // round fit results to three significant digits

    // Beautify histograms
    auto beautifyHist = [](TH1D* h) {
        h->SetFillColor(kAzure+1);
        h->SetLineColor(kAzure+4);
        h->SetLineWidth(2);
    };

    // Canvases first, so the Gaussian fits are drawn on explicit canvases.
    // Fit option "QL0": Q = quiet, L = likelihood method, 0 = do not draw the
    // function (the canvas is drawn later, explicitly).
    TCanvas* c1 = new TCanvas("c1", "Residuals", 1200, 600);
    TCanvas* c2 = new TCanvas("c2", "Pulls", 1200, 600);
    c1->Divide(2, 1);
    c2->Divide(2, 1);

    // Fit the residual and pull histograms with a Gaussian
    hResU->Fit("gaus", "QL0");
    hResV->Fit("gaus", "QL0");
    hPullU->Fit("gaus", "QL0");
    hPullV->Fit("gaus", "QL0");
    TF1* fitResU = hResU->GetFunction("gaus");
    TF1* fitResV = hResV->GetFunction("gaus");
    TF1* fitPullU = hPullU->GetFunction("gaus");
    TF1* fitPullV = hPullV->GetFunction("gaus");
    if (fitResU && fitResV && fitPullU && fitPullV) {
        std::cout << "Residual U: mean = " << fitResU->GetParameter(1)
                  << ", sigma = " << fitResU->GetParameter(2) << std::endl;
        std::cout << "Residual V: mean = " << fitResV->GetParameter(1)
                  << ", sigma = " << fitResV->GetParameter(2) << std::endl;
        std::cout << "Pull U: mean = " << fitPullU->GetParameter(1)
                  << ", sigma = " << fitPullU->GetParameter(2) << std::endl;
        std::cout << "Pull V: mean = " << fitPullV->GetParameter(1)
                  << ", sigma = " << fitPullV->GetParameter(2) << std::endl;
    }
    std::cout << "Number of failed fits: " << n_failed << " out of " << N_RUNS << std::endl;
    // Under/overflow counts, so range-limited histograms cannot silently drop
    // tails (GetRMS/GetMean ignore out-of-range entries).
    const auto underOverflow = [](const TH1D* h) {
      return h->GetBinContent(0) + h->GetBinContent(h->GetNbinsX() + 1);
    };
    std::cout << "Residual U/V under+overflow: " << underOverflow(hResU) << " / "
              << underOverflow(hResV) << ", pull U/V: " << underOverflow(hPullU)
              << " / " << underOverflow(hPullV) << std::endl;

    // Statistical checks — the exit code reflects them, so CTest is a real
    // test, not a smoke test. Bands are several sigma wide at N_RUNS = 2000
    // (RMS error of a pull width ~ 1/sqrt(2N) ~ 0.016).
    int nFailedChecks = 0;
    const auto checkStat = [&](bool ok, const std::string& what) {
        if (!ok) {
            ++nFailedChecks;
            std::cout << "  CHECK FAILED: " << what << std::endl;
        }
    };
    checkStat(n_failed == 0, "no failed fits");
    checkStat(std::abs(hResU->GetMean()) < 4 * hResU->GetMeanError() &&
                  std::abs(hResV->GetMean()) < 4 * hResV->GetMeanError(),
              "residual means consistent with 0");
    checkStat(hResU->GetRMS() > 0.5 * SMEAR / std::sqrt(N_POINTS) &&
                  hResU->GetRMS() < 3.0 * SMEAR / std::sqrt(N_POINTS),
              "residual U RMS in the expected band (~2*SMEAR/sqrt(N) at the plane)");
    checkStat(std::abs(hPullU->GetMean()) < 0.1 && std::abs(hPullV->GetMean()) < 0.1,
              "pull means ~ 0");
    checkStat(hPullU->GetRMS() > 0.8 && hPullU->GetRMS() < 1.2 &&
                  hPullV->GetRMS() > 0.8 && hPullV->GetRMS() < 1.2,
              "pull RMS ~ 1 (fitted covariance consistent)");
    checkStat(underOverflow(hResU) == 0 && underOverflow(hResV) == 0 &&
                  underOverflow(hPullU) == 0 && underOverflow(hPullV) == 0,
              "no under/overflow entries");

    // Beautify histograms and fit lines
    hResU->GetXaxis()->SetTitle("residual / unit lengths");
    hResU->GetYaxis()->SetTitle("Entries");
    beautifyHist(hResU);

    hResV->GetXaxis()->SetTitle("residual / unit lengths");
    hResV->GetYaxis()->SetTitle("Entries");
    beautifyHist(hResV);

    hPullU->GetXaxis()->SetTitle("pull");
    hPullU->GetYaxis()->SetTitle("Entries");
    beautifyHist(hPullU);

    hPullV->GetXaxis()->SetTitle("pull");
    hPullV->GetYaxis()->SetTitle("Entries");
    beautifyHist(hPullV);

    if (fitResU) { fitResU->SetLineColor(kOrange+7); fitResU->SetLineWidth(2); }
    if (fitResV) { fitResV->SetLineColor(kOrange+7); fitResV->SetLineWidth(2); }
    if (fitPullU) { fitPullU->SetLineColor(kOrange+7); fitPullU->SetLineWidth(2); }
    if (fitPullV) { fitPullV->SetLineColor(kOrange+7); fitPullV->SetLineWidth(2); }

    // PNG & PDF output (c1/c2 were created above, before the fits)
    c1->cd(1);
    hResU->Draw("HIST");
    if (fitResU) fitResU->Draw("same");
    c1->cd(2);
    hResV->Draw("HIST");
    if (fitResV) fitResV->Draw("same");

    c1->SaveAs("residuals.png");
    c1->SaveAs("residuals.pdf");

    c2->cd(1);
    hPullU->Draw("HIST");
    if (fitPullU) fitPullU->Draw("same");
    c2->cd(2);
    hPullV->Draw("HIST");
    if (fitPullV) fitPullV->Draw("same");

    c2->SaveAs("pulls.png");
    c2->SaveAs("pulls.pdf");

    // Store all histograms in a ROOT file
    TFile fout("fit_results.root", "RECREATE");
    hResU->Write();
    hResV->Write();
    hSigmaU->Write();
    hSigmaV->Write();
    hPullU->Write();
    hPullV->Write();
    hPValue->Write();
    hChi2->Write();
    hNDF->Write();
    hChi2NDF->Write();
    fout.Close();

    if (nFailedChecks == 0) {
        std::cout << "ALL STATISTICAL CHECKS PASSED" << std::endl;
        return 0;
    }
    std::cout << nFailedChecks << " STATISTICAL CHECKS FAILED" << std::endl;
    return 1;
}

