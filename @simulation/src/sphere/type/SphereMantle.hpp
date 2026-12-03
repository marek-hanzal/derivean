#pragma once

#include "geometry/type/Vec3.hpp"
#include "spectral/type/SpectralBasis.hpp"

#include <array>
#include <cstdint>
#include <memory>
#include <vector>

namespace derivean::sim {

// Discrete deep-mantle thermal plume conduit anchored in the high-viscosity lower mantle
// (Richards, Duncan & Courtillot 1989; Campbell & Griffiths 1990; Sleep 1990; Steinberger & O'Connell 1998).
struct MantlePlume {
    uint64_t id{};              // deterministic monotonic conduit id
    geometry::Vec3 position{};            // unit ECEF position on S²
    double excessKelvin{};      // K peak thermal excess above ambient mantle (150–300 K)
    double radiusRad{};         // rad Gaussian conduit half-width on S² (head ~750 km -> tail ~200 km)
    double ageYears{};          // yr elapsed since plume head arrival
    double headDurationYears{}; // yr broad plume-head LIP surge duration (~3 Myr)
    double lifetimeYears{};     // yr total active conduit lifetime (~40–200 Myr)
    double buoyancyFluxKgS{};   // kg/s Sleep (1990) buoyancy flux B = rho_m * alpha * dT * Q_vol

    bool isHeadActive() const { return ageYears < headDurationYears; }
    bool operator==(const MantlePlume& o) const {
        return id == o.id
            && position.x == o.position.x && position.y == o.position.y && position.z == o.position.z
            && excessKelvin == o.excessKelvin && radiusRad == o.radiusRad
            && ageYears == o.ageYears && headDurationYears == o.headDurationYears
            && lifetimeYears == o.lifetimeYears && buoyancyFluxKgS == o.buoyancyFluxKgS;
    }
};

struct PlumeSample {
    double excessKelvin{};       // K Gaussian-weighted plume thermal excess at queried point
    double upwellingRatePerYr{}; // 1/yr local vertical conduit upwelling divergence
    uint64_t plumeId{};          // id of the dominant plume conduit (0 if outside all conduits)
    bool isPlumeHead{};          // true when dominant conduit is in its broad plume-head LIP surge
};

// Reduced spherical mantle with thermal upwellings and downwellings.
struct SphereMantle {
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

    const spectral::SpectralBasis& spectralBasis() const { return *basis; }
};

struct MantleSample {
    double temp{};        // K anomaly
    geometry::Vec3 velocity;        // m/yr ECEF tangent vector
    double divergence{};  // 1/yr
};

struct MantleInterpolation {
    std::array<int, 4> nodes{};
    double longitude{};
    double latitude{};
};

// Precomputed per-node ECEF velocity and polar-ring averages for O(1) cell sampling on the crust grid.
struct MantleSampleCache {
    std::vector<geometry::Vec3> velEcef;
    double northTemp{}, southTemp{};
    double northDiv{}, southDiv{};
    geometry::Vec3 northVel{}, southVel{};
};

} // namespace derivean::sim
