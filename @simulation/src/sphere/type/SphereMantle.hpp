#pragma once

#include "geometry/type/Vec3.hpp"
#include "sphere/type/SpectralAir.hpp"

#include <array>
#include <vector>

namespace derivean::sim {

// Reduced spherical mantle with thermal upwellings and downwellings.
struct SphereMantle {
    SpectralBasis basis;
    std::vector<double> temp;         // K, mantle thermal anomaly θ on Gauss-Legendre grid
    std::vector<double> velEast;      // m/yr, mantle basal flow east component
    std::vector<double> velNorth;     // m/yr, mantle basal flow north component
    std::vector<double> divergence;   // 1/yr, surface mantle divergence (>0 upwelling/ridge, <0 subduction)
    double rmsSpeed{};                 // m/yr, area-weighted coherent convective speed
    double peakSpeed{};                // m/yr, greatest sampled speed, used for integration cadence
    double omega{};                   // rad/s, planetary rotation rate from deep-time tidal braking
    double dayHours{24.0};            // h, current solar day length
    double radiogenicHeat{1.0};       // dimensionless internal heat production relative to present Earth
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

} // namespace derivean::sim
