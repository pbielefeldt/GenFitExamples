#include "TrackResolutionConfig.h"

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
#include <TH2D.h>
#include <TCanvas.h>
#include <TFile.h>
#include <TF1.h>
#include <TRandom3.h>
#include <TLorentzVector.h>
#include <TVector3.h>
#include <TVectorD.h>
#include <TMatrixDSym.h>
#include <TLatex.h>
#include <TStyle.h>
#include <TLegend.h>

#include <iostream>
#include <vector>
#include <memory>
#include <cmath>

// === Helper Functions ===

// Generate a random unit vector (uniform on unit sphere)
TVector3 randomUnitVector(TRandom3& rnd) {
    // Marsaglia's method: generate random point in unit sphere and normalize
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

// Generate hits along a track
// trackDir: unit vector direction of the track
// nHits: number of hits to generate
// rnd: random number generator
// trueHits: output vector for true hit positions
// measHits: output vector for measured (smeared) hit positions
void generateHits(
    const TVector3& trackDir,
    int nHits,
    TRandom3& rnd,
    std::vector<TVector3>& trueHits,
    std::vector<TVector3>& measHits
) {
    trueHits.clear();
    measHits.clear();
    
    // Generate hits at random distances from origin
    // We want hits spread along the track direction
    double totalLength = 0.0;
    
    for (int i = 0; i < nHits; ++i) {
        // Random distance from origin for this hit
        // We want hits to be spread out, so use a range that ensures good coverage
        double r = rnd.Uniform(R_MIN, R_MAX);
        
        // Project onto track direction
        TVector3 truePos = r * trackDir;
        
        // Smear the position
        TVector3 measPos(
            rnd.Gaus(truePos.X(), SMEAR_X),
            rnd.Gaus(truePos.Y(), SMEAR_Y),
            rnd.Gaus(truePos.Z(), SMEAR_Z)
        );
        
        trueHits.push_back(truePos);
        measHits.push_back(measPos);
    }
}

// Calculate Point of Closest Approach (POCA) to origin for a straight line
// trackPos: any point on the track
// trackDir: unit vector direction of the track
// Returns: the POCA position and the parameter t at POCA
TVector3 calculatePOCA(const TVector3& trackPos, const TVector3& trackDir) {
    // For a line: r(t) = trackPos + t * trackDir
    // POCA to origin: minimize ||r(t)||^2
    // d/dt (||r(t)||^2) = 2 * (trackPos + t*trackDir) . trackDir = 0
    // t = - (trackPos . trackDir) / (trackDir . trackDir)
    // Since trackDir is unit vector: t = - (trackPos . trackDir)
    
    double t = -trackPos.Dot(trackDir);
    return trackPos + t * trackDir;
}

// Calculate POCA with covariance propagation
// This calculates the POCA position and its covariance matrix
// trackPos: position on track
// trackDir: unit direction vector
// posCov: 3x3 covariance of trackPos
// dirCov: 3x3 covariance of trackDir (if known, else zero)
// Returns: pair of (POCA position, POCA covariance)
std::pair<TVector3, TMatrixDSym> calculatePOCAWithCovariance(
    const TVector3& trackPos,
    const TVector3& trackDir,
    const TMatrixDSym& posCov
) {
    // POCA position
    double t = -trackPos.Dot(trackDir);
    TVector3 pocaPos = trackPos + t * trackDir;
    
    // Covariance propagation: pocaPos = trackPos + t * trackDir
    // Since trackDir is assumed to be exact (unit vector), we only propagate
    // the uncertainty from trackPos
    // J = d(pocaPos)/d(trackPos) = I + t * d(trackDir)/d(trackPos)
    // But trackDir is constant, so J = I
    // Actually: pocaPos_i = trackPos_i + t * trackDir_i
    // where t = -trackPos_j * trackDir_j
    // So: d(pocaPos_i)/d(trackPos_j) = delta_ij - trackDir_i * trackDir_j
    
    // Covariance propagation for POCA
    // POCA: r_poca = r - (r . d) * d, where d is unit direction vector
    // Jacobian: J_ij = delta_ij - d_i * d_j
    TMatrixDSym pocaCov(3);
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            double J_i[3] = {0.0, 0.0, 0.0};
            double J_j[3] = {0.0, 0.0, 0.0};
            for (int k = 0; k < 3; ++k) {
                // Use array indexing for TVector3
                double d_i = (i == 0 ? trackDir.X() : (i == 1 ? trackDir.Y() : trackDir.Z()));
                double d_j = (j == 0 ? trackDir.X() : (j == 1 ? trackDir.Y() : trackDir.Z()));
                double d_k = (k == 0 ? trackDir.X() : (k == 1 ? trackDir.Y() : trackDir.Z()));
                J_i[k] = (i == k ? 1.0 : 0.0) - d_i * d_k;
                J_j[k] = (j == k ? 1.0 : 0.0) - d_j * d_k;
            }
            double val = 0.0;
            for (int k = 0; k < 3; ++k) {
                for (int l = 0; l < 3; ++l) {
                    val += J_i[k] * posCov(k, l) * J_j[l];
                }
            }
            pocaCov(i, j) = val;
        }
    }
    
    return {pocaPos, pocaCov};
}

// Calculate vertex from multiple POCA positions with their covariances
// Uses weighted least squares: v = (sum C_i^-1)^-1 * (sum C_i^-1 * r_i)
// pocaPositions: vector of POCA positions
// pocaCovariances: vector of POCA covariances
// Returns: pair of (vertex position, vertex covariance)
std::pair<TVector3, TMatrixDSym> calculateVertex(
    const std::vector<TVector3>& pocaPositions,
    const std::vector<TMatrixDSym>& pocaCovariances
) {
    int n = pocaPositions.size();
    if (n == 0) {
        return {TVector3(0,0,0), TMatrixDSym()};
    }
    
    if (n == 1) {
        return {pocaPositions[0], pocaCovariances[0]};
    }
    
    // Sum of inverse covariances
    TMatrixDSym sumInvCov(3);
    sumInvCov.Zero();
    
    // Sum of inverse covariance times position
    TVectorD sumInvCovR(3);
    sumInvCovR.Zero();
    
    for (int i = 0; i < n; ++i) {
        const TMatrixDSym& cov = pocaCovariances[i];
        TMatrixDSym invCov = cov;
        
        // Invert the covariance matrix
        double det = invCov.Determinant();
        if (std::abs(det) < 1e-20) {
            // Singular matrix, skip this track
            continue;
        }
        invCov.Invert();
        
        sumInvCov += invCov;
        
        for (int j = 0; j < 3; ++j) {
            for (int k = 0; k < 3; ++k) {
                // Get the k-th component of the position vector
                double pos_k = (k == 0 ? pocaPositions[i].X() : (k == 1 ? pocaPositions[i].Y() : pocaPositions[i].Z()));
                sumInvCovR(j) += invCov(j, k) * pos_k;
            }
        }
    }
    
    // Vertex covariance = (sum InvCov)^-1
    TMatrixDSym vertexCov = sumInvCov;
    double det = vertexCov.Determinant();
    if (std::abs(det) < 1e-20) {
        // Fallback: use first track's covariance
        return {pocaPositions[0], pocaCovariances[0]};
    }
    vertexCov.Invert();
    
    // Vertex position = (sum InvCov)^-1 * (sum InvCov * r)
    TVector3 vertexPos;
    for (int j = 0; j < 3; ++j) {
        double val = 0.0;
        for (int k = 0; k < 3; ++k) {
            val += vertexCov(j, k) * sumInvCovR(k);
        }
        // Set the j-th component of vertexPos
        if (j == 0) vertexPos.SetX(val);
        else if (j == 1) vertexPos.SetY(val);
        else vertexPos.SetZ(val);
    }
    
    return {vertexPos, vertexCov};
}

// Process a single event with multiple tracks
void processEvent(
    TRandom3& rnd,
    int eventId,
    // Histograms for single-track analysis
    TH1D* hSingleDCAR,
    TH1D* hSingleDCAX,
    TH1D* hSingleDCAY,
    TH1D* hSingleDCAZ,
    TH1D* hSingleDCAPull,
    TH1D* hSingleDCAUncertainty,
    // Histograms for multi-track analysis
    TH1D* hVertexR,
    TH1D* hVertexX,
    TH1D* hVertexY,
    TH1D* hVertexZ,
    TH1D* hVertexPull,
    TH1D* hVertexUncertainty,
    TH2D* hVertexUncertaintyVsNTracks,
    // Histograms for fit quality
    TH1D* hChi2,
    TH1D* hNDF,
    TH1D* hChi2NDF,
    TH1D* hPValue,
    int& nFailedFits,
    int& nSingleTrackEvents,
    int& nMultiTrackEvents
) {
    // Determine number of tracks for this event
    int nTracks = rnd.Integer(N_TRACKS_MAX - N_TRACKS_MIN + 1) + N_TRACKS_MIN;
    
    // Generate tracks and hits
    std::vector<TVector3> trackDirections;
    std::vector<std::vector<TVector3>> trueHitsPerTrack;
    std::vector<std::vector<TVector3>> measHitsPerTrack;
    
    for (int i = 0; i < nTracks; ++i) {
        TVector3 dir = randomUnitVector(rnd);
        trackDirections.push_back(dir);
        
        // Number of hits for this track (Poisson around mean)
        int nHits = rnd.Poisson(N_HITS_MEAN);
        if (nHits < 3) nHits = 3; // Need at least 3 hits for fitting
        
        std::vector<TVector3> trueHits, measHits;
        generateHits(dir, nHits, rnd, trueHits, measHits);
        
        trueHitsPerTrack.push_back(trueHits);
        measHitsPerTrack.push_back(measHits);
    }
    
    // Reconstruct tracks using GenFit
    std::vector<genfit::Track*> reconstructedTracks;
    std::vector<TVector3> reconstructedPOCAPositions;
    std::vector<TMatrixDSym> reconstructedPOCACovariances;
    
    for (int i = 0; i < nTracks; ++i) {
        const auto& measHits = measHitsPerTrack[i];
        const auto& trueHits = trueHitsPerTrack[i];
        const TVector3& dir = trackDirections[i];
        
        // Create track representation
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
            cov(0, 0) = SMEAR_X * SMEAR_X;
            cov(1, 1) = SMEAR_Y * SMEAR_Y;
            cov(2, 2) = SMEAR_Z * SMEAR_Z;
            
            auto* meas = new genfit::SpacepointMeasurement(xyz, cov, 0, j, nullptr);
            track.insertPoint(new genfit::TrackPoint(meas, &track));
        }
        
        // Set initial seed state
        // Use the first hit as the seed position
        TVectorD seedState(6);
        seedState[0] = measHits[0].X();
        seedState[1] = measHits[0].Y();
        seedState[2] = measHits[0].Z();
        seedState[3] = dir.X();
        seedState[4] = dir.Y();
        seedState[5] = dir.Z();
        
        TMatrixDSym seedCov(6);
        seedCov.UnitMatrix();
        seedCov(0, 0) = SMEAR_X * SMEAR_X * 10.0; // Larger initial uncertainty
        seedCov(1, 1) = SMEAR_Y * SMEAR_Y * 10.0;
        seedCov(2, 2) = SMEAR_Z * SMEAR_Z * 10.0;
        seedCov(3, 3) = 0.1 * 0.1; // Direction uncertainty
        seedCov(4, 4) = 0.1 * 0.1;
        seedCov(5, 5) = 0.1 * 0.1;
        
        track.setStateSeed(seedState);
        track.setCovSeed(seedCov);
        
        // Run the fit
        genfit::KalmanFitterRefTrack fitter;
        bool fitSuccess = false;
        try {
            fitter.processTrack(&track);
            auto* fitStatus = track.getFitStatus(rep);
            if (fitStatus && fitStatus->isFitConverged()) {
                fitSuccess = true;
                
                // Store fit quality
                hChi2->Fill(fitStatus->getChi2());
                hNDF->Fill(fitStatus->getNdf());
                if (fitStatus->getNdf() > 0) {
                    hChi2NDF->Fill(fitStatus->getChi2() / fitStatus->getNdf());
                }
                hPValue->Fill(fitStatus->getPVal());
                
                // Get fitted state at first point
                auto state = track.getFittedState(0);
                const TVector3 fitPos = state.getPos();
                const TVector3 fitDir = state.getDir();
                const TMatrixDSym cov6D = rep->get6DCov(state);
                
                // Extract 3x3 position covariance
                TMatrixDSym posCov(3);
                for (int a = 0; a < 3; ++a) {
                    for (int b = 0; b < 3; ++b) {
                        posCov(a, b) = cov6D(a, b);
                    }
                }
                
                // Calculate POCA to origin
                auto [pocaPos, pocaCov] = calculatePOCAWithCovariance(fitPos, fitDir, posCov);
                
                reconstructedTracks.push_back(new genfit::Track(track));
                reconstructedPOCAPositions.push_back(pocaPos);
                reconstructedPOCACovariances.push_back(pocaCov);
            }
        } catch (const genfit::Exception& e) {
            fitSuccess = false;
        }
        
        if (!fitSuccess) {
            nFailedFits++;
            // Clean up
            delete rep;
            for (size_t j = 0; j < track.getNumPoints(); ++j) {
                delete track.getPoint(j);
            }
        }
    }
    
    // Analyze results
    int nGoodTracks = reconstructedTracks.size();
    
    if (nGoodTracks == 0) {
        // No successfully fitted tracks
        for (auto* t : reconstructedTracks) delete t;
        return;
    }
    
    if (nGoodTracks == 1) {
        // Single-track event: analyze POCA
        nSingleTrackEvents++;
        
        const TVector3& pocaPos = reconstructedPOCAPositions[0];
        const TMatrixDSym& pocaCov = reconstructedPOCACovariances[0];
        
        // True vertex is at origin (0,0,0)
        TVector3 residual = pocaPos;
        double dcaR = residual.Mag();
        
        // Calculate uncertainty on DCA
        // For small residuals, the uncertainty on ||r|| is approximately
        // sqrt(r^T * Cov * r / ||r||^2)
        // But for POCA at origin, we use the trace approximation or full propagation
        // Simplified: use sqrt of diagonal elements for x, y, z
        double sigmaX = std::sqrt(pocaCov(0, 0));
        double sigmaY = std::sqrt(pocaCov(1, 1));
        double sigmaZ = std::sqrt(pocaCov(2, 2));
        
        // Uncertainty on R = sqrt(x^2 + y^2 + z^2)
        // Using error propagation: sigma_R^2 = (x^2 * sigma_x^2 + y^2 * sigma_y^2 + z^2 * sigma_z^2) / R^2
        double sigmaR = 0.0;
        if (dcaR > 0) {
            sigmaR = std::sqrt(
                (residual.X() * residual.X() * pocaCov(0, 0) +
                 residual.Y() * residual.Y() * pocaCov(1, 1) +
                 residual.Z() * residual.Z() * pocaCov(2, 2) +
                 2.0 * residual.X() * residual.Y() * pocaCov(0, 1) +
                 2.0 * residual.X() * residual.Z() * pocaCov(0, 2) +
                 2.0 * residual.Y() * residual.Z() * pocaCov(1, 2)) / (dcaR * dcaR)
            );
        }
        
        // Fill histograms
        hSingleDCAR->Fill(dcaR);
        hSingleDCAX->Fill(residual.X());
        hSingleDCAY->Fill(residual.Y());
        hSingleDCAZ->Fill(residual.Z());
        hSingleDCAUncertainty->Fill(sigmaR);
        
        if (sigmaR > 0) {
            hSingleDCAPull->Fill(dcaR / sigmaR);
        }
        
    } else {
        // Multi-track event: analyze vertex
        nMultiTrackEvents++;
        
        // Calculate vertex from all tracks
        auto [vertexPos, vertexCov] = calculateVertex(
            reconstructedPOCAPositions, 
            reconstructedPOCACovariances
        );
        
        // True vertex is at origin (0,0,0)
        TVector3 residual = vertexPos;
        double vertexR = residual.Mag();
        
        // Calculate uncertainty on vertex R
        double sigmaX = std::sqrt(vertexCov(0, 0));
        double sigmaY = std::sqrt(vertexCov(1, 1));
        double sigmaZ = std::sqrt(vertexCov(2, 2));
        
        double sigmaR = 0.0;
        if (vertexR > 0) {
            sigmaR = std::sqrt(
                (residual.X() * residual.X() * vertexCov(0, 0) +
                 residual.Y() * residual.Y() * vertexCov(1, 1) +
                 residual.Z() * residual.Z() * vertexCov(2, 2) +
                 2.0 * residual.X() * residual.Y() * vertexCov(0, 1) +
                 2.0 * residual.X() * residual.Z() * vertexCov(0, 2) +
                 2.0 * residual.Y() * residual.Z() * vertexCov(1, 2)) / (vertexR * vertexR)
            );
        }
        
        // Fill histograms
        hVertexR->Fill(vertexR);
        hVertexX->Fill(residual.X());
        hVertexY->Fill(residual.Y());
        hVertexZ->Fill(residual.Z());
        hVertexUncertainty->Fill(sigmaR);
        hVertexUncertaintyVsNTracks->Fill(nGoodTracks, sigmaR);
        
        if (sigmaR > 0) {
            hVertexPull->Fill(vertexR / sigmaR);
        }
    }
    
    // Clean up
    for (auto* t : reconstructedTracks) {
        delete t;
    }
}

int main() {
    std::cout << "=== Track Resolution Example ===" << std::endl;
    std::cout << "Simulating " << N_EVENTS << " events with " 
              << N_TRACKS_MIN << "-" << N_TRACKS_MAX << " tracks each" << std::endl;
    std::cout << "Average " << N_HITS_MEAN << " hits per track" << std::endl;
    std::cout << "Hit smearing: (" << SMEAR_X << ", " << SMEAR_Y << ", " << SMEAR_Z << ") cm" << std::endl;
    
    // Initialize GenFit global services
    genfit::FieldManager::getInstance()->init(new genfit::ConstField(B_FIELD_X, B_FIELD_Y, B_FIELD_Z));
    genfit::MaterialEffects::getInstance()->init(new genfit::TGeoMaterialInterface());
    if (!USE_MATERIAL_EFFECTS) {
        genfit::MaterialEffects::getInstance()->setNoEffects();
    }
    
    TRandom3 rnd(42); // Fixed seed for reproducibility
    
    // === Create Histograms ===
    
    // Single-track DCA histograms
    TH1D* hSingleDCAR = new TH1D("hSingleDCAR", "Single Track DCA to Origin (R)", 100, 0, 5.0);
    TH1D* hSingleDCAX = new TH1D("hSingleDCAX", "Single Track DCA (X)", 100, -2.5, 2.5);
    TH1D* hSingleDCAY = new TH1D("hSingleDCAY", "Single Track DCA (Y)", 100, -2.5, 2.5);
    TH1D* hSingleDCAZ = new TH1D("hSingleDCAZ", "Single Track DCA (Z)", 100, -2.5, 2.5);
    TH1D* hSingleDCAPull = new TH1D("hSingleDCAPull", "Single Track DCA Pull", 100, -5, 5);
    TH1D* hSingleDCAUncertainty = new TH1D("hSingleDCAUncertainty", "Single Track DCA Uncertainty", 100, 0, 2.0);
    
    // Multi-track vertex histograms
    TH1D* hVertexR = new TH1D("hVertexR", "Vertex DCA to Origin (R)", 100, 0, 2.0);
    TH1D* hVertexX = new TH1D("hVertexX", "Vertex DCA (X)", 100, -1.0, 1.0);
    TH1D* hVertexY = new TH1D("hVertexY", "Vertex DCA (Y)", 100, -1.0, 1.0);
    TH1D* hVertexZ = new TH1D("hVertexZ", "Vertex DCA (Z)", 100, -1.0, 1.0);
    TH1D* hVertexPull = new TH1D("hVertexPull", "Vertex Pull", 100, -5, 5);
    TH1D* hVertexUncertainty = new TH1D("hVertexUncertainty", "Vertex Uncertainty", 100, 0, 1.0);
    TH2D* hVertexUncertaintyVsNTracks = new TH2D("hVertexUncertaintyVsNTracks", 
        "Vertex Uncertainty vs Number of Tracks", 
        N_TRACKS_MAX - N_TRACKS_MIN + 1, N_TRACKS_MIN - 0.5, N_TRACKS_MAX + 0.5, 
        100, 0, 1.0);
    
    // Fit quality histograms
    TH1D* hChi2 = new TH1D("hChi2", "Chi2", 100, 0, 100);
    TH1D* hNDF = new TH1D("hNDF", "NDF", 50, 0, 50);
    TH1D* hChi2NDF = new TH1D("hChi2NDF", "Chi2/NDF", 100, 0, 10);
    TH1D* hPValue = new TH1D("hPValue", "P-Value", 100, 0, 1);
    
    int nFailedFits = 0;
    int nSingleTrackEvents = 0;
    int nMultiTrackEvents = 0;
    
    // === Main Event Loop ===
    std::cout << "Processing events..." << std::endl;
    for (int i = 0; i < N_EVENTS; ++i) {
        if (i % 100 == 0) {
            std::cout << "  Event " << i << " / " << N_EVENTS << std::endl;
        }
        
        processEvent(
            rnd, i,
            hSingleDCAR, hSingleDCAX, hSingleDCAY, hSingleDCAZ, hSingleDCAPull, hSingleDCAUncertainty,
            hVertexR, hVertexX, hVertexY, hVertexZ, hVertexPull, hVertexUncertainty, hVertexUncertaintyVsNTracks,
            hChi2, hNDF, hChi2NDF, hPValue,
            nFailedFits, nSingleTrackEvents, nMultiTrackEvents
        );
    }
    
    std::cout << "Processing complete." << std::endl;
    std::cout << "Failed fits: " << nFailedFits << std::endl;
    std::cout << "Single-track events: " << nSingleTrackEvents << std::endl;
    std::cout << "Multi-track events: " << nMultiTrackEvents << std::endl;
    
    // === Fit and Analyze Histograms ===
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptFit(1);
    gStyle->SetOptStat(1);
    gStyle->SetFitFormat(".3g");
    
    // Fit single-track DCA distributions
    TF1* fitSingleDCAR = nullptr;
    TF1* fitSingleDCAX = nullptr;
    TF1* fitSingleDCAY = nullptr;
    TF1* fitSingleDCAZ = nullptr;
    
    if (hSingleDCAR->GetEntries() > 10) {
        hSingleDCAR->Fit("gaus", "Q");
        fitSingleDCAR = hSingleDCAR->GetFunction("gaus");
    }
    if (hSingleDCAX->GetEntries() > 10) {
        hSingleDCAX->Fit("gaus", "Q");
        fitSingleDCAX = hSingleDCAX->GetFunction("gaus");
    }
    if (hSingleDCAY->GetEntries() > 10) {
        hSingleDCAY->Fit("gaus", "Q");
        fitSingleDCAY = hSingleDCAY->GetFunction("gaus");
    }
    if (hSingleDCAZ->GetEntries() > 10) {
        hSingleDCAZ->Fit("gaus", "Q");
        fitSingleDCAZ = hSingleDCAZ->GetFunction("gaus");
    }
    
    // Fit multi-track vertex distributions
    TF1* fitVertexR = nullptr;
    TF1* fitVertexX = nullptr;
    TF1* fitVertexY = nullptr;
    TF1* fitVertexZ = nullptr;
    
    if (hVertexR->GetEntries() > 10) {
        hVertexR->Fit("gaus", "Q");
        fitVertexR = hVertexR->GetFunction("gaus");
    }
    if (hVertexX->GetEntries() > 10) {
        hVertexX->Fit("gaus", "Q");
        fitVertexX = hVertexX->GetFunction("gaus");
    }
    if (hVertexY->GetEntries() > 10) {
        hVertexY->Fit("gaus", "Q");
        fitVertexY = hVertexY->GetFunction("gaus");
    }
    if (hVertexZ->GetEntries() > 10) {
        hVertexZ->Fit("gaus", "Q");
        fitVertexZ = hVertexZ->GetFunction("gaus");
    }
    
    // Fit pull distributions
    TF1* fitSinglePull = nullptr;
    TF1* fitVertexPull = nullptr;
    
    if (hSingleDCAPull->GetEntries() > 10) {
        hSingleDCAPull->Fit("gaus", "Q");
        fitSinglePull = hSingleDCAPull->GetFunction("gaus");
    }
    if (hVertexPull->GetEntries() > 10) {
        hVertexPull->Fit("gaus", "Q");
        fitVertexPull = hVertexPull->GetFunction("gaus");
    }
    
    // === Print Summary ===
    std::cout << "\n=== Results Summary ===" << std::endl;
    
    std::cout << "\nSingle Track DCA Resolution:" << std::endl;
    if (fitSingleDCAR) {
        std::cout << "  R: mean = " << fitSingleDCAR->GetParameter(1) 
                  << ", sigma = " << fitSingleDCAR->GetParameter(2) << std::endl;
    }
    if (fitSingleDCAX) {
        std::cout << "  X: mean = " << fitSingleDCAX->GetParameter(1) 
                  << ", sigma = " << fitSingleDCAX->GetParameter(2) << std::endl;
    }
    if (fitSingleDCAY) {
        std::cout << "  Y: mean = " << fitSingleDCAY->GetParameter(1) 
                  << ", sigma = " << fitSingleDCAY->GetParameter(2) << std::endl;
    }
    if (fitSingleDCAZ) {
        std::cout << "  Z: mean = " << fitSingleDCAZ->GetParameter(1) 
                  << ", sigma = " << fitSingleDCAZ->GetParameter(2) << std::endl;
    }
    if (fitSinglePull) {
        std::cout << "  Pull: mean = " << fitSinglePull->GetParameter(1) 
                  << ", sigma = " << fitSinglePull->GetParameter(2) << std::endl;
    }
    
    std::cout << "\nMulti-Track Vertex Resolution:" << std::endl;
    if (fitVertexR) {
        std::cout << "  R: mean = " << fitVertexR->GetParameter(1) 
                  << ", sigma = " << fitVertexR->GetParameter(2) << std::endl;
    }
    if (fitVertexX) {
        std::cout << "  X: mean = " << fitVertexX->GetParameter(1) 
                  << ", sigma = " << fitVertexX->GetParameter(2) << std::endl;
    }
    if (fitVertexY) {
        std::cout << "  Y: mean = " << fitVertexY->GetParameter(1) 
                  << ", sigma = " << fitVertexY->GetParameter(2) << std::endl;
    }
    if (fitVertexZ) {
        std::cout << "  Z: mean = " << fitVertexZ->GetParameter(1) 
                  << ", sigma = " << fitVertexZ->GetParameter(2) << std::endl;
    }
    if (fitVertexPull) {
        std::cout << "  Pull: mean = " << fitVertexPull->GetParameter(1) 
                  << ", sigma = " << fitVertexPull->GetParameter(2) << std::endl;
    }
    
    std::cout << "\nFit Quality:" << std::endl;
    std::cout << "  Mean Chi2/NDF = " << hChi2NDF->GetMean() << std::endl;
    std::cout << "  Mean P-Value = " << hPValue->GetMean() << std::endl;
    
    // === Create Plots ===
    
    // Style
    auto beautifyHist = [](TH1D* h, const char* title, int color) {
        h->SetTitle(title);
        h->SetFillColor(color + 1);
        h->SetLineColor(color + 4);
        h->SetLineWidth(2);
        h->GetXaxis()->SetTitleOffset(1.2);
        h->GetYaxis()->SetTitleOffset(1.4);
    };
    
    // Single-track DCA plots
    TCanvas* c1 = new TCanvas("c1", "Single Track DCA", 1200, 800);
    c1->Divide(2, 2);
    
    c1->cd(1);
    beautifyHist(hSingleDCAR, "Single Track DCA (R);DCA [cm];Entries", kAzure);
    hSingleDCAR->Draw("HIST");
    if (fitSingleDCAR) fitSingleDCAR->Draw("same");
    
    c1->cd(2);
    beautifyHist(hSingleDCAX, "Single Track DCA (X);DCA_x [cm];Entries", kAzure);
    hSingleDCAX->Draw("HIST");
    if (fitSingleDCAX) fitSingleDCAX->Draw("same");
    
    c1->cd(3);
    beautifyHist(hSingleDCAY, "Single Track DCA (Y);DCA_y [cm];Entries", kAzure);
    hSingleDCAY->Draw("HIST");
    if (fitSingleDCAY) fitSingleDCAY->Draw("same");
    
    c1->cd(4);
    beautifyHist(hSingleDCAZ, "Single Track DCA (Z);DCA_z [cm];Entries", kAzure);
    hSingleDCAZ->Draw("HIST");
    if (fitSingleDCAZ) fitSingleDCAZ->Draw("same");
    
    c1->SaveAs("single_track_dca.png");
    c1->SaveAs("single_track_dca.pdf");
    
    // Single-track pull and uncertainty
    TCanvas* c2 = new TCanvas("c2", "Single Track Pull and Uncertainty", 1200, 600);
    c2->Divide(2, 1);
    
    c2->cd(1);
    beautifyHist(hSingleDCAPull, "Single Track DCA Pull;Pull;Entries", kAzure);
    hSingleDCAPull->Draw("HIST");
    if (fitSinglePull) fitSinglePull->Draw("same");
    
    c2->cd(2);
    beautifyHist(hSingleDCAUncertainty, "Single Track DCA Uncertainty;#sigma [cm];Entries", kAzure);
    hSingleDCAUncertainty->Draw("HIST");
    
    c2->SaveAs("single_track_pull_uncertainty.png");
    c2->SaveAs("single_track_pull_uncertainty.pdf");
    
    // Multi-track vertex plots
    TCanvas* c3 = new TCanvas("c3", "Multi-Track Vertex", 1200, 800);
    c3->Divide(2, 2);
    
    c3->cd(1);
    beautifyHist(hVertexR, "Vertex DCA (R);DCA [cm];Entries", kRed);
    hVertexR->Draw("HIST");
    if (fitVertexR) fitVertexR->Draw("same");
    
    c3->cd(2);
    beautifyHist(hVertexX, "Vertex DCA (X);DCA_x [cm];Entries", kRed);
    hVertexX->Draw("HIST");
    if (fitVertexX) fitVertexX->Draw("same");
    
    c3->cd(3);
    beautifyHist(hVertexY, "Vertex DCA (Y);DCA_y [cm];Entries", kRed);
    hVertexY->Draw("HIST");
    if (fitVertexY) fitVertexY->Draw("same");
    
    c3->cd(4);
    beautifyHist(hVertexZ, "Vertex DCA (Z);DCA_z [cm];Entries", kRed);
    hVertexZ->Draw("HIST");
    if (fitVertexZ) fitVertexZ->Draw("same");
    
    c3->SaveAs("vertex_dca.png");
    c3->SaveAs("vertex_dca.pdf");
    
    // Vertex pull and uncertainty
    TCanvas* c4 = new TCanvas("c4", "Vertex Pull and Uncertainty", 1200, 600);
    c4->Divide(2, 1);
    
    c4->cd(1);
    beautifyHist(hVertexPull, "Vertex Pull;Pull;Entries", kRed);
    hVertexPull->Draw("HIST");
    if (fitVertexPull) fitVertexPull->Draw("same");
    
    c4->cd(2);
    beautifyHist(hVertexUncertainty, "Vertex Uncertainty;#sigma [cm];Entries", kRed);
    hVertexUncertainty->Draw("HIST");
    
    c4->SaveAs("vertex_pull_uncertainty.png");
    c4->SaveAs("vertex_pull_uncertainty.pdf");
    
    // Vertex uncertainty vs number of tracks
    TCanvas* c5 = new TCanvas("c5", "Vertex Uncertainty vs N Tracks", 800, 600);
    hVertexUncertaintyVsNTracks->SetTitle("Vertex Uncertainty vs Number of Tracks");
    hVertexUncertaintyVsNTracks->GetXaxis()->SetTitle("Number of Tracks");
    hVertexUncertaintyVsNTracks->GetYaxis()->SetTitle("Vertex Uncertainty [cm]");
    hVertexUncertaintyVsNTracks->Draw("COLZ");
    c5->SaveAs("vertex_uncertainty_vs_ntracks.png");
    c5->SaveAs("vertex_uncertainty_vs_ntracks.pdf");
    
    // Fit quality plots
    TCanvas* c6 = new TCanvas("c6", "Fit Quality", 1200, 600);
    c6->Divide(2, 2);
    
    c6->cd(1);
    hChi2->Draw("HIST");
    c6->cd(2);
    hNDF->Draw("HIST");
    c6->cd(3);
    hChi2NDF->Draw("HIST");
    c6->cd(4);
    hPValue->Draw("HIST");
    
    c6->SaveAs("fit_quality.png");
    c6->SaveAs("fit_quality.pdf");
    
    // Comparison: Single vs Multi-track
    TCanvas* c7 = new TCanvas("c7", "Single vs Multi-Track Resolution", 800, 600);
    
    // Overlay single and multi-track R distributions
    hSingleDCAR->SetLineColor(kBlue);
    hSingleDCAR->SetFillColor(kBlue - 9);
    hSingleDCAR->SetFillStyle(3001);
    hVertexR->SetLineColor(kRed);
    hVertexR->SetFillColor(kRed - 9);
    hVertexR->SetFillStyle(3001);
    
    double maxSingle = hSingleDCAR->GetMaximum();
    double maxVertex = hVertexR->GetMaximum();
    hSingleDCAR->Scale(1.0 / maxSingle);
    hVertexR->Scale(1.0 / maxVertex);
    
    hSingleDCAR->Draw("HIST");
    hVertexR->Draw("HIST same");
    
    TLegend* leg = new TLegend(0.6, 0.7, 0.85, 0.85);
    leg->AddEntry(hSingleDCAR, "Single Track DCA", "f");
    leg->AddEntry(hVertexR, "Multi-Track Vertex", "f");
    leg->Draw();
    
    c7->SaveAs("single_vs_multi_resolution.png");
    c7->SaveAs("single_vs_multi_resolution.pdf");
    
    // === Save ROOT File ===
    TFile fout("track_resolution_results.root", "RECREATE");
    
    // Single-track histograms
    hSingleDCAR->Write();
    hSingleDCAX->Write();
    hSingleDCAY->Write();
    hSingleDCAZ->Write();
    hSingleDCAPull->Write();
    hSingleDCAUncertainty->Write();
    
    // Multi-track histograms
    hVertexR->Write();
    hVertexX->Write();
    hVertexY->Write();
    hVertexZ->Write();
    hVertexPull->Write();
    hVertexUncertainty->Write();
    hVertexUncertaintyVsNTracks->Write();
    
    // Fit quality histograms
    hChi2->Write();
    hNDF->Write();
    hChi2NDF->Write();
    hPValue->Write();
    
    fout.Close();
    
    std::cout << "\nResults saved to track_resolution_results.root" << std::endl;
    std::cout << "Plots saved to PNG and PDF files" << std::endl;
    
    // Clean up
    delete c1;
    delete c2;
    delete c3;
    delete c4;
    delete c5;
    delete c6;
    delete c7;
    
    return 0;
}
