#pragma once

#include "geometry/type/Vec3.hpp"

#include <cstdint>

namespace derivean::impacts {

// Authoritative record of a major planetary impact shock for deep-time ledgers and teleconnections.
struct ImpactShock {
    uint64_t id{};
    double ageYears{};         // planetary age when the impact occurred (yr)
    geometry::Vec3 unitDir{};  // ECEF unit direction on S²
    double energyJoules{};     // total impact kinetic energy (J)
    double emittedMassKg{};    // impactor + fine ejecta mass (kg)
    double craterDiameterKm{}; // final crater diameter (km)

    bool operator==(const ImpactShock& o) const {
        return id == o.id && ageYears == o.ageYears
            && unitDir.x == o.unitDir.x && unitDir.y == o.unitDir.y && unitDir.z == o.unitDir.z
            && energyJoules == o.energyJoules && emittedMassKg == o.emittedMassKg
            && craterDiameterKm == o.craterDiameterKm;
    }
};

} // namespace derivean::impacts
