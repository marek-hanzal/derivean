#pragma once

#include "geometry/type/Vec3.hpp"

#include <cstdint>

namespace derivean::weather {

// Authoritative record of an extreme atmospheric storm event for planetary ledgers.
struct ExtremeStormEvent {
    uint64_t id{};
    double ageYears{};        // planetary age when the storm occurred (yr)
    geometry::Vec3 unitDir{}; // ECEF unit direction on S²
    double energyJoules{};    // integrated storm kinetic/latent energy (J)
    double emittedMassKg{};   // precipitated/entrained moisture mass (kg)
    double peakWindMs{};      // peak sustained wind speed (m/s)

    bool operator==(const ExtremeStormEvent& o) const {
        return id == o.id && ageYears == o.ageYears
            && unitDir.x == o.unitDir.x && unitDir.y == o.unitDir.y && unitDir.z == o.unitDir.z
            && energyJoules == o.energyJoules && emittedMassKg == o.emittedMassKg
            && peakWindMs == o.peakWindMs;
    }
};

} // namespace derivean::weather
