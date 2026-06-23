#include <Track.h>
#include <TrackPoint.h>
#include <SpacepointMeasurement.h>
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
#include <TVectorD.h>
#include <TMatrixDSym.h>

#include <iostream>
#include <vector>

// === Configuration ===
constexpr int N_HITS = 20;           // Fixed number of hits per track
constexpr int N_EVENTS = 500;        // Number of events
constexpr double SMEAR = 0.5;        // Measurement error (cm)
constexpr double PARTICLE_MASS = 0.105658; // Muon mass (GeV/c^2)

// Generate random unit vector (uniform on unit sphere)
TVector3 randomUnitVector(TRandom3& rnd) {
    double x, y, z, r2;
    do {
        x = rnd.Uniform(-1.0, 1.0);
        y = rnd.Uniform(-1.0, 1.0);
        z = rnd.Uniform(-1.0, 1.0);
        r2 = x*x + y*y + z*z;
    } while (r2 > 1.0 || r2 == 0.0);
    double r = std::sqrt(r2);
    return TVector3(x/r, y/r, z/r);
}

int main() {
    std::cout << "=== Minimal Track Resolution Example ===" << std::endl;
    std::cout << "Simulating " << N_EVENTS << " events with " << N_HITS << " hits per track" << std::endl;
    std::cout << "Hit smearing: " << SMEAR << " cm" << std::endl;
    
    // Initialize GenFit
    genfit::FieldManager::getInstance()->init(new genfit::ConstField(0., 0., 0.));
    genfit::MaterialEffects::getInstance()->init(new genfit::TGeoMaterialInterface());
    genfit::MaterialEffects::getInstance()->setNoEffects();
    
    TRandom3 rnd(42);
    
    // Histograms
    TH1D* hDCAR = new TH1D("hDCAR", "DCA to Origin (R);DCA [cm];Entries", 100, 0, 2.0);
    TH1D* hDCAPull = new TH1D("hDCAPull", "DCA Pull;Pull;Entries", 100, -5, 5);
    TH1D* hChi2NDF = new TH1D("hChi2NDF", "Chi2/NDF;Chi2/NDF;Entries", 100, 0, 5);
    
    int nFailed = 0;
    
    // Main loop
    for (int i = 0; i < N_EVENTS; ++i) {
        // Generate track direction (from origin)
        TVector3 dir = randomUnitVector(rnd);
        
        // Generate hits along the track
        std::vector<TVector3> trueHits, measHits;
        for (int j = 0; j < N_HITS; ++j) {
            double r = rnd.Uniform(10.0, 100.0);
            TVector3 truePos = r * dir;
            TVector3 measPos(
                rnd.Gaus(truePos.X(), SMEAR),
                rnd.Gaus(truePos.Y(), SMEAR),
                rnd.Gaus(truePos.Z(), SMEAR)
            );
            trueHits.push_back(truePos);
            measHits.push_back(measPos);
        }
        
        // Create GenFit track
        auto* rep = new genfit::RKTrackRep(PARTICLE_MASS);
        genfit::Track track;
        track.addTrackRep(rep);
        
        // Add measurements
        for (size_t j = 0; j < measHits.size(); ++j) {
            TVectorD xyz(3);
            xyz[0] = measHits[j].X();
            xyz[1] = measHits[j].Y();
            xyz[2] = measHits[j].Z();
            
            TMatrixDSym cov(3);
            cov.UnitMatrix();
            cov *= (SMEAR * SMEAR);
            
            auto* meas = new genfit::SpacepointMeasurement(xyz, cov, 0, j, nullptr);
            track.insertPoint(new genfit::TrackPoint(meas, &track));
        }
        
        // Set seed state
        TVectorD seedState(6);
        seedState[0] = measHits[0].X();
        seedState[1] = measHits[0].Y();
        seedState[2] = measHits[0].Z();
        seedState[3] = dir.X();
        seedState[4] = dir.Y();
        seedState[5] = dir.Z();
        
        TMatrixDSym seedCov(6);
        seedCov.UnitMatrix();
        seedCov *= (SMEAR * SMEAR * 10.0);
        
        track.setStateSeed(seedState);
        track.setCovSeed(seedCov);
        
        // Fit
        genfit::KalmanFitterRefTrack fitter;
        bool fitSuccess = false;
        try {
            fitter.processTrack(&track);
            auto* fitStatus = track.getFitStatus(rep);
            if (fitStatus && fitStatus->isFitConverged()) {
                fitSuccess = true;
                hChi2NDF->Fill(fitStatus->getChi2() / fitStatus->getNdf());
                
                // Get fitted state
                auto state = track.getFittedState(0);
                
                // Extrapolate to POCA at origin using GenFit's built-in method
                // This propagates the state to the point of closest approach to (0,0,0)
                // and automatically handles covariance propagation
                TVector3 origin(0, 0, 0);
                double length = rep->extrapolateToPoint(state, origin, false, true);
                
                // Get position and covariance at POCA
                TVector3 pocaPos = rep->getPos(state);
                TMatrixDSym cov6D = rep->get6DCov(state);
                
                // Extract 3x3 position covariance
                TMatrixDSym posCov(3);
                for (int a = 0; a < 3; ++a) {
                    for (int b = 0; b < 3; ++b) {
                        posCov(a, b) = cov6D(a, b);
                    }
                }
                
                // Calculate DCA (distance from origin to POCA)
                double dcaR = pocaPos.Mag();
                
                // Calculate uncertainty on DCA using GenFit's covariance
                // sigma_R^2 = r^T * Cov * r / R^2
                double sigmaR = 0.0;
                if (dcaR > 0) {
                    sigmaR = std::sqrt(
                        (pocaPos.X() * pocaPos.X() * posCov(0, 0) +
                         pocaPos.Y() * pocaPos.Y() * posCov(1, 1) +
                         pocaPos.Z() * pocaPos.Z() * posCov(2, 2) +
                         2.0 * pocaPos.X() * pocaPos.Y() * posCov(0, 1) +
                         2.0 * pocaPos.X() * pocaPos.Z() * posCov(0, 2) +
                         2.0 * pocaPos.Y() * pocaPos.Z() * posCov(1, 2)) / (dcaR * dcaR)
                    );
                }
                
                // Fill histograms
                hDCAR->Fill(dcaR);
                if (sigmaR > 0) {
                    hDCAPull->Fill(dcaR / sigmaR);
                }
            }
        } catch (const genfit::Exception& e) {
            fitSuccess = false;
        }
        
        if (!fitSuccess) {
            nFailed++;
        }
        
        // Clean up
        delete rep;
        for (size_t j = 0; j < track.getNumPoints(); ++j) {
            delete track.getPoint(j);
        }
    }
    
    // Output results
    std::cout << "\nFailed fits: " << nFailed << " / " << N_EVENTS << std::endl;
    
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptFit(1);
    gStyle->SetFitFormat(".3g");
    
    // Fit histograms
    TF1* fitR = nullptr;
    TF1* fitPull = nullptr;
    
    if (hDCAR->GetEntries() > 10) {
        hDCAR->Fit("gaus", "Q");
        fitR = hDCAR->GetFunction("gaus");
    }
    if (hDCAPull->GetEntries() > 10) {
        hDCAPull->Fit("gaus", "Q");
        fitPull = hDCAPull->GetFunction("gaus");
    }
    
    std::cout << "\n=== Results ===" << std::endl;
    if (fitR) {
        std::cout << "DCA R: mean = " << fitR->GetParameter(1) 
                  << ", sigma = " << fitR->GetParameter(2) << " cm" << std::endl;
    }
    if (fitPull) {
        std::cout << "DCA Pull: mean = " << fitPull->GetParameter(1) 
                  << ", sigma = " << fitPull->GetParameter(2) << std::endl;
    }
    std::cout << "Mean Chi2/NDF = " << hChi2NDF->GetMean() << std::endl;
    
    // Save plots
    TCanvas* c1 = new TCanvas("c1", "DCA", 1200, 600);
    c1->Divide(2, 1);
    c1->cd(1);
    hDCAR->Draw("HIST");
    if (fitR) fitR->Draw("same");
    c1->cd(2);
    hDCAPull->Draw("HIST");
    if (fitPull) fitPull->Draw("same");
    c1->SaveAs("minimal_dca.png");
    c1->SaveAs("minimal_dca.pdf");
    
    // Save ROOT file
    TFile fout("minimal_track_resolution.root", "RECREATE");
    hDCAR->Write();
    hDCAPull->Write();
    hChi2NDF->Write();
    fout.Close();
    
    std::cout << "Results saved to minimal_track_resolution.root" << std::endl;
    
    delete c1;
    return 0;
}
