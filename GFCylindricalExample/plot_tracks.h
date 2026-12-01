#ifndef GFCYLINDRICAL_EXAMPLE_PLOT_TRACKS_H
#define GFCYLINDRICAL_EXAMPLE_PLOT_TRACKS_H

// Visualization of the generated tracks with ROOT: the cylindrical target is
// drawn as a wireframe (two rims + longitudinal lines), every plotted track
// as a single TGraph polyline through its sampled true trajectory (straight
// for B = 0, curved for B != 0), and the hits as dots in the track's color.
// The canvas is saved as <baseName>.png and <baseName>.pdf.
//
// ROOT's native 3D rendering is unreliable in batch mode (e.g. inside a
// container without a display), so we do a simple orthographic 3D -> 2D
// projection ourselves and draw everything as plain 2D TGraph objects in a
// TMultiGraph (which owns and deletes the graphs it holds).

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include <TAxis.h>
#include <TCanvas.h>
#include <TGraph.h>
#include <TMultiGraph.h>
#include <TROOT.h>
#include <TVector3.h>

#include "cylindrical_geometry.h"
#include "hits.h"
#include "tracks.h"

// At most this many tracks are drawn — with thousands of tracks the picture
// would be unreadable anyway (and slow). The main file stores trajectories
// and hits only for the first kMaxTracksToPlot tracks.
constexpr std::size_t kMaxTracksToPlot = 25;

// Viewing angles of the orthographic projection (in radians).
constexpr double kViewTheta = 60.0 * kPi / 180.0; // elevation
constexpr double kViewPhi = -60.0 * kPi / 180.0;  // azimuth

// Orthographic projection of a 3D point onto the 2D canvas:
// rotate by phi around the Z axis, then tilt by theta around the new X axis.
inline void projectTo2D(const TVector3& p, double& u, double& v) {
  u = -p.X() * std::sin(kViewPhi) + p.Y() * std::cos(kViewPhi);
  v = -p.X() * std::cos(kViewPhi) * std::sin(kViewTheta) -
      p.Y() * std::sin(kViewPhi) * std::sin(kViewTheta) + p.Z() * std::cos(kViewTheta);
}

// Add the hits as dot markers to the multigraph, in the given color.
inline void addHitMarkers(TMultiGraph& mg, const std::vector<McHit>& hits,
                          int color) {
  TGraph* hitGraph = new TGraph(static_cast<int>(hits.size())); // owned by the multigraph
  for (std::size_t j = 0; j < hits.size(); ++j) {
    double u, v;
    projectTo2D(hits[j].position, u, v);
    hitGraph->SetPoint(static_cast<int>(j), u, v);
  }
  hitGraph->SetMarkerColor(color);
  hitGraph->SetMarkerStyle(20); // full circle
  hitGraph->SetMarkerSize(0.6);
  mg.Add(hitGraph, "P");
}

// Draw the cylinder wireframe, one polyline per track trajectory, and the
// hits as markers. axisRange sets the +/- range of both axes in cm (use a
// small value for a zoomed view of the target region). Only the first
// trajectories.size() entries (at most kMaxTracksToPlot) are drawn.
inline void drawTracks(const std::vector<McTrack>& tracks,
                       const std::vector<std::vector<TVector3>>& trajectories,
                       const std::vector<std::vector<McHit>>& allHits,
                       const std::string& baseName, double axisRange = 115.0) {
  gROOT->SetBatch(kTRUE); // no display needed, e.g. inside a container

  TMultiGraph mg;
  const int cylinderColor = kGray + 2;

  // --- wireframe of the cylinder: one TGraph per rim circle plus one for
  //     all longitudinal lines ---
  constexpr int kRimSegments = 64;      // segments per rim circle
  constexpr int kLongitudinalLines = 8; // lines connecting the two rims
  for (const double z : {-kCylinderHalfLength, kCylinderHalfLength}) {
    TGraph* rim = new TGraph(kRimSegments + 1); // owned by the multigraph
    for (int i = 0; i <= kRimSegments; ++i) {
      const double phi = 2.0 * kPi * i / kRimSegments;
      double u, v;
      projectTo2D(TVector3(kCylinderRadius * std::cos(phi),
                           kCylinderRadius * std::sin(phi), z), u, v);
      rim->SetPoint(i, u, v);
    }
    rim->SetLineColor(cylinderColor);
    rim->SetLineWidth(1);
    mg.Add(rim, "L");
  }
  {
    TGraph* longi = new TGraph(2 * kLongitudinalLines); // owned by the multigraph
    for (int k = 0; k < kLongitudinalLines; ++k) {
      const double phi = 2.0 * kPi * k / kLongitudinalLines;
      double u, v;
      projectTo2D(TVector3(kCylinderRadius * std::cos(phi),
                           kCylinderRadius * std::sin(phi), -kCylinderHalfLength), u, v);
      longi->SetPoint(2 * k, u, v);
      projectTo2D(TVector3(kCylinderRadius * std::cos(phi),
                           kCylinderRadius * std::sin(phi), kCylinderHalfLength), u, v);
      longi->SetPoint(2 * k + 1, u, v);
    }
    longi->SetLineColor(cylinderColor);
    longi->SetLineWidth(1);
    mg.Add(longi, "L");
  }

  // --- one polyline per track: a single TGraph with all trajectory points,
  //     drawn as a connected line ("L") ---
  const int colorWheel[] = {kBlue,        kRed,         kGreen + 2, kMagenta,
                            kOrange + 1,  kCyan + 1,    kViolet,    kAzure + 2};
  constexpr int kNumColors = sizeof(colorWheel) / sizeof(colorWheel[0]);

  const std::size_t nPlot = std::min(tracks.size(), kMaxTracksToPlot);
  for (std::size_t i = 0; i < nPlot; ++i) {
    const int color = colorWheel[i % kNumColors];
    const std::vector<TVector3>& traj = trajectories.at(i);

    TGraph* line = new TGraph(static_cast<int>(traj.size())); // owned by the multigraph
    for (std::size_t j = 0; j < traj.size(); ++j) {
      double u, v;
      projectTo2D(traj[j], u, v);
      line->SetPoint(static_cast<int>(j), u, v);
    }
    line->SetLineColor(color);
    line->SetLineWidth(2);
    mg.Add(line, "L");

    addHitMarkers(mg, allHits.at(i), color);
  }

  // Draw everything on a square 2D canvas (equal axis ranges, so the
  // projection is not squashed). Note: for a TMultiGraph the X range is set
  // with GetXaxis()->SetLimits, but the Y range only with
  // SetMinimum/SetMaximum (GetYaxis()->SetLimits has no effect on what is
  // drawn) — set both, otherwise a "zoomed" view still spans the full range
  // on one axis and looks stretched.
  TCanvas canvas("canvas", "Tracks in the cylindrical target", 900, 900);
  mg.Draw("A");
  mg.SetTitle(("Tracks emerging from the cylindrical target (showing " +
               std::to_string(nPlot) + " tracks, cut at " +
               std::to_string(static_cast<int>(kTrackLength)) + " cm)")
                  .c_str());
  mg.GetXaxis()->SetTitle("cm");
  mg.GetYaxis()->SetTitle("cm");
  mg.GetXaxis()->SetLimits(-axisRange, axisRange);
  mg.SetMinimum(-axisRange);
  mg.SetMaximum(axisRange);
  canvas.Modified();
  canvas.Update();
  canvas.SaveAs((baseName + ".png").c_str());
  canvas.SaveAs((baseName + ".pdf").c_str());
}

#endif // GFCYLINDRICAL_EXAMPLE_PLOT_TRACKS_H
