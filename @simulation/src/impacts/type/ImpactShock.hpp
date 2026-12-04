#pragma once

#include "geometry/type/Vec3.hpp"

namespace derivean::impacts {

// Authoritative record of a major planetary impact shock for deep-time ledgers and teleconnections.
struct ImpactShock {
    double ageYears{};         // planetary age when the impact occurred (yr)
    geometry::Vec3 unitDir{};  // ECEF unit direction on S^2
    double kineticEnergyJ{};   // total impact kinetic energy (J)
    double ejectaMassKg{};     // impactor + fine ejecta mass (kg)
    double craterDiameterKm{}; // final crater diameter (km)

    bool operator==(const ImpactShock& o) const {
        return ageYears == o.ageYears
            && unitDir.x == o.unitDir.x && unitDir.y == o.unitDir.y && unitDir.z == o.unitDir.z
            && kineticEnergyJ == o.kineticEnergyJ && ejectaMassKg == o.ejectaMassKg
            && craterDiameterKm == o.craterDiameterKm;
    }
};

} // namespace derivean::impacts
