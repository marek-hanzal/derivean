#pragma once

#include "geometry/type/Vec3.hpp"

namespace derivean::weather {

// Authoritative record of an extreme atmospheric storm event for planetary ledgers.
struct ExtremeStormEvent {
    double ageYears{};        // planetary age when the storm occurred (yr)
    geometry::Vec3 unitDir{}; // ECEF unit direction on S^2
    double energyJoules{};    // integrated storm kinetic/latent energy (J)
    double massKg{};          // precipitated/entrained moisture mass (kg)
    double peakWindMs{};      // peak sustained wind speed (m/s)

    bool operator==(const ExtremeStormEvent& o) const {
        return ageYears == o.ageYears
            && unitDir.x == o.unitDir.x && unitDir.y == o.unitDir.y && unitDir.z == o.unitDir.z
            && energyJoules == o.energyJoules && massKg == o.massKg
            && peakWindMs == o.peakWindMs;
    }
};

} // namespace derivean::weather
