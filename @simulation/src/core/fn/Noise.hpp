#pragma once

#include "core/type/Vec.hpp"

#include <cstdint>

namespace derivean::core {

// Noise only supplies seeded heterogeneity (initial roughness, rock quality, facies boundaries).
// A positive period makes the lattice wrap after that many lattice cells on both axes.
double gradientNoise(uint64_t seed, double x, double z, int period = 0);
double fractalNoise(uint64_t seed, double x, double z, int octaves, double gain = 0.5, int period = 0);
double ridgedNoise(uint64_t seed, double x, double z, int octaves, double gain = 0.5, int period = 0);
double valueNoise3(uint64_t seed, double x, double y, double z);

// Gradient noise in three dimensions (Perlin 2002: quintic fade, twelve edge gradients), for patterns
// that live on the sphere or in the 3D material space: no lattice axis of a face, no seam. Values
// about in [-1, 1]; fractalNoise3 sums orthonormal-rotated octaves (zero Cartesian axis alignment).
double gradientNoise3(uint64_t seed, double x, double y, double z);
double fractalNoise3(uint64_t seed, double x, double y, double z, int octaves, double gain = 0.5);

// Exact orthonormal 3×3 rotation (det = +1) & its transpose for breaking cubic-lattice alignment
// between multi-octave 3D noise layers while preserving exact analytic derivatives via R^T.
void rotateNoise3(double& x, double& y, double& z);
void unrotateNoise3(double& x, double& y, double& z);

struct Noise3Grad {
    double value{};
    double dx{};
    double dy{};
    double dz{};
};

// Analytic value and partial derivatives (∂n/∂x, ∂n/∂y, ∂n/∂z) of Perlin 2002 3D gradient noise
// computed in a single 8-corner hash pass (zero finite-difference overhead).
Noise3Grad gradientNoise3Grad(uint64_t seed, double x, double y, double z);

struct CellularSite {
    double nearest{}, second{};   // distances in lattice units
    int64_t cellX{}, cellZ{};     // lattice cell that owns the nearest site
    Vec2 site{};                  // position of the nearest site in lattice units
    int64_t otherX{}, otherZ{};   // lattice cell of the second nearest site
    Vec2 other{};
};

CellularSite cellularNoise(uint64_t seed, double x, double z, double jitter = 0.9, int period = 0);

} // namespace derivean::core
