#pragma once

#include "geometry/type/Vec3.hpp"
#include "sphere/type/SpectralBasis.hpp"

#include <array>
#include <memory>
#include <vector>

namespace derivean::sim {

// Reduced spherical mantle with thermal upwellings and downwellings.
struct SphereMantle {
    std::shared_ptr<const SpectralBasis> basis; // shared immutable spectral basis (zero copy across seeks)
    std::vector<double> temp;         // K, mantle thermal anomaly θ on Gauss-Legendre grid
    std::vector<double> velEast;      // m/yr, mantle basal flow east component
    std::vector<double> velNorth;     // m/yr, mantle basal flow north component
    std::vector<double> divergence;   // 1/yr, surface mantle divergence (>0 upwelling/ridge, <0 subduction)
    double rmsSpeed{};                // m/yr, area-weighted coherent convective speed
    double peakSpeed{};               // m/yr, greatest sampled speed, used for integration cadence
    double lastStokesScale{};         // cached Stokes buoyancy multiplier for O(N) rescaling without SHT
    double omega{};                   // rad/s, planetary rotation rate from deep-time tidal braking
    double dayHours{24.0};            // h, current solar day length
    double radiogenicHeat{1.0};       // dimensionless internal heat production relative to present Earth

    const SpectralBasis& spectralBasis() const { return *basis; }
};

struct MantleSample {
    double temp{};        // K anomaly
    Vec3 velocity;        // m/yr ECEF tangent vector
    double divergence{};  // 1/yr
};

struct MantleInterpolation {
    std::array<int, 4> nodes{};
    double longitude{};
    double latitude{};
};

// Precomputed per-node ECEF velocity and polar-ring averages for O(1) cell sampling on the crust grid.
struct MantleSampleCache {
    std::vector<Vec3> velEcef;
    double northTemp{}, southTemp{};
    double northDiv{}, southDiv{};
    Vec3 northVel{}, southVel{};
};

} // namespace derivean::sim
