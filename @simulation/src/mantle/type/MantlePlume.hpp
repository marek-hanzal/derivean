#pragma once

#include "geometry/type/Vec3.hpp"

#include <cstdint>

namespace derivean::mantle {

// Discrete deep-mantle thermal plume conduit anchored in the high-viscosity lower mantle
// (Richards, Duncan & Courtillot 1989; Campbell & Griffiths 1990; Sleep 1990; Steinberger & O'Connell 1998).
struct MantlePlume {
    uint64_t id{};              // deterministic monotonic conduit id
    geometry::Vec3 position{};  // unit ECEF position on S²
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

} // namespace derivean::mantle
