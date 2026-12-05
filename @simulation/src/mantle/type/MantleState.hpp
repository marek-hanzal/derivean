#pragma once

#include "mantle/type/MantlePlume.hpp"
#include "spectral/type/SpectralBasis.hpp"

#include <cstdint>
#include <memory>
#include <vector>

namespace derivean::mantle {

// Reduced spherical mantle with thermal upwellings, downwellings, and deep plume conduits.
struct MantleState {
    std::shared_ptr<const spectral::SpectralBasis> basis; // shared immutable spectral basis (zero copy across seeks)
    std::vector<double> temp;               // K, mantle thermal anomaly θ on Gauss-Legendre grid
    std::vector<double> velEast;            // m/yr, mantle basal flow east component
    std::vector<double> velNorth;           // m/yr, mantle basal flow north component
    std::vector<double> divergence;         // 1/yr, surface mantle divergence (>0 upwelling/ridge, <0 subduction)
    std::vector<double> dynamicTopographyM; // m, air-loaded Stokes surface dynamic topography (-tau_rr(1)/(rho_asth*g)), zero-mean
    std::vector<MantlePlume> plumes;        // active discrete deep-mantle plume conduits (CMB-anchored)
    uint64_t nextPlumeId{1};                // deterministic monotonic plume conduit id generator
    double rmsSpeed{};                      // m/yr, area-weighted coherent convective speed
    double peakSpeed{};                     // m/yr, greatest sampled speed, used for integration cadence
    double lastStokesScale{};               // cached Stokes buoyancy multiplier for O(N) rescaling without SHT
    double omega{};                         // rad/s, planetary rotation rate from deep-time tidal braking
    double dayHours{24.0};                  // h, current solar day length
    double radiogenicHeat{1.0};             // dimensionless internal heat production relative to present Earth

    bool operator==(const MantleState&) const = default;

    const spectral::SpectralBasis& spectralBasis() const { return *basis; }
};

} // namespace derivean::mantle
