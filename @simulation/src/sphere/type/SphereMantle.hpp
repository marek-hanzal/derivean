#pragma once

#include "geometry/type/Vec3.hpp"
#include "sphere/type/SpectralAir.hpp"

#include <vector>

namespace derivean::sim {

// Self-consistent spherical mantle convection state (Rayleigh-Bénard poloidal upwellings/downwellings
// + Coriolis toroidal vortices driving basal torque on rigid spherical plates).
struct SphereMantle {
    SpectralBasis basis;
    std::vector<double> temp;         // K, mantle thermal anomaly θ on Gauss-Legendre grid
    std::vector<double> vorticity;    // 1/yr, toroidal vorticity ζ_m (rotation + viscosity-gradient torque)
    std::vector<double> vortRe;       // spectral ζ_m real modes
    std::vector<double> vortIm;       // spectral ζ_m imaginary modes
    std::vector<double> velEast;      // m/yr, mantle basal flow east component
    std::vector<double> velNorth;     // m/yr, mantle basal flow north component
    std::vector<double> divergence;   // 1/yr, surface mantle divergence (>0 upwelling/ridge, <0 subduction)
    double omega{};                   // rad/s, planetary rotation rate from deep-time tidal braking
    double dayHours{24.0};            // h, current solar day length
    double radiogenicHeat{1.0};       // dimensionless internal heat production relative to present Earth
    double yieldStress{1.0};          // dimensionless lithospheric yield stress (lowered once liquid water exists)
};

struct MantleSample {
    double temp{};        // K anomaly
    Vec3 velocity;        // m/yr ECEF tangent vector
    double divergence{};  // 1/yr
    double vorticity{};   // 1/yr
};

} // namespace derivean::sim
