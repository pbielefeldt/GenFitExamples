#ifndef GFCYLINDRICAL_EXAMPLE_CYLINDRICAL_GEOMETRY_H
#define GFCYLINDRICAL_EXAMPLE_CYLINDRICAL_GEOMETRY_H

// Cylindrical detector geometry for the GFCylindricalExample.
//
// The cylinder is aligned with the Z axis and centered at the origin:
//
//     x^2 + y^2 <= kCylinderRadius^2
//     -kCylinderHalfLength <= z <= +kCylinderHalfLength
//
// Tracks are supposed to emerge from this cylinder (e.g. from a target or
// luminous region inside it). All lengths are given in centimeters.

#include <cmath>
#include <random>

// Pi (M_PI is not standard C++).
constexpr double kPi = 3.14159265358979323846;

// Radius of the cylinder in cm.
constexpr double kCylinderRadius = 4.0;

// Half-length of the cylinder along the Z axis in cm.
// The full length of the cylinder is therefore 2 * kCylinderHalfLength.
constexpr double kCylinderHalfLength = 8.0;

// A simple 3D point in lab coordinates (x, y, z), in cm.
struct McPoint3D {
  double x;
  double y;
  double z;
};

// Draw a random point uniformly distributed on the lateral (curved) surface
// of the cylinder. The azimuthal angle phi is uniform in [0, 2*pi) and the
// z coordinate is uniform in [-kCylinderHalfLength, +kCylinderHalfLength].
inline McPoint3D randomPointOnCylinderSurface(std::mt19937& rng) {
  std::uniform_real_distribution<double> phiDist(0.0, 2.0 * kPi);
  std::uniform_real_distribution<double> zDist(-kCylinderHalfLength,
                                                kCylinderHalfLength);

  const double phi = phiDist(rng);
  const double z = zDist(rng);

  return McPoint3D{kCylinderRadius * std::cos(phi),
                 kCylinderRadius * std::sin(phi), z};
}

// Draw a random point uniformly distributed inside the cylinder volume.
// The radius is sampled as kCylinderRadius * sqrt(u) with u uniform in
// [0, 1] so that the point density is uniform over the cross section.
inline McPoint3D randomPointInCylinderVolume(std::mt19937& rng) {
  std::uniform_real_distribution<double> phiDist(0.0, 2.0 * kPi);
  std::uniform_real_distribution<double> uDist(0.0, 1.0);
  std::uniform_real_distribution<double> zDist(-kCylinderHalfLength,
                                                kCylinderHalfLength);

  const double phi = phiDist(rng);
  const double r = kCylinderRadius * std::sqrt(uDist(rng));
  const double z = zDist(rng);

  return McPoint3D{r * std::cos(phi), r * std::sin(phi), z};
}

#endif // GFCYLINDRICAL_EXAMPLE_CYLINDRICAL_GEOMETRY_H
