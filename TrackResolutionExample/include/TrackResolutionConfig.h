#ifndef TRACK_RESOLUTION_CONFIG_H
#define TRACK_RESOLUTION_CONFIG_H

// === Configuration Parameters ===

// Track generation
static constexpr int N_TRACKS_MIN = 1;      // Minimum number of tracks per event
static constexpr int N_TRACKS_MAX = 15;     // Maximum number of tracks per event
static constexpr int N_EVENTS = 500;        // Number of events to simulate

// Hit generation
static constexpr int N_HITS_MEAN = 20;      // Average number of hits per track
static constexpr double HIT_SPACING_MIN = 5.0;   // Minimum distance between hits (cm)
static constexpr double HIT_SPACING_MAX = 15.0;  // Maximum distance between hits (cm)
static constexpr double R_MIN = 10.0;      // Minimum radius for hits (cm)
static constexpr double R_MAX = 100.0;     // Maximum radius for hits (cm)

// Measurement errors (configurable per coordinate)
static constexpr double SMEAR_X = 0.5;      // Gaussian sigma for x measurements (cm)
static constexpr double SMEAR_Y = 0.5;      // Gaussian sigma for y measurements (cm)
static constexpr double SMEAR_Z = 0.5;      // Gaussian sigma for z measurements (cm)

// Particle type (muon by default)
static constexpr double PARTICLE_MASS = 0.105658;  // Muon mass (GeV/c^2)
static constexpr double PARTICLE_P = 10.0;    // Momentum (GeV/c)

// Magnetic field (zero for straight tracks initially)
static constexpr double B_FIELD_X = 0.0;    // Tesla
static constexpr double B_FIELD_Y = 0.0;    // Tesla
static constexpr double B_FIELD_Z = 0.0;    // Tesla

// Material effects
static constexpr bool USE_MATERIAL_EFFECTS = false;

#endif // TRACK_RESOLUTION_CONFIG_H
