#pragma once

#include "geometry/type/Vec3.hpp"
#include "tectonics/constant/Slab.hpp"

namespace derivean::tectonics {

// Record at most one great megathrust event per upper-mantle slab residence cycle
// (DeepSlabResidenceYears = 24 Myr; Syracuse et al. 2010; Stein & Stein 1996).
inline constexpr double MegathrustCooldownYears = DeepSlabResidenceYears;

// Typed domain event for a great megathrust earthquake rupture along a convergent plate boundary
// (Hanks & Kanamori 1979; Heuret et al. 2011; Wells & Coppersmith 1994).
struct MegathrustRupture {
    double ageYears{};          // planetary age when the rupture occurred (yr)
    geometry::Vec3 unitDir{};   // ECEF unit direction on S^2
    double seismicEnergyJ{};    // radiated seismic energy E_s (J)
    double rupturedMassKg{};    // fault-zone ruptured rock mass (kg)
    double momentMagnitudeMw{}; // moment magnitude (Mw)

    bool operator==(const MegathrustRupture& o) const {
        return ageYears == o.ageYears
            && unitDir.x == o.unitDir.x && unitDir.y == o.unitDir.y && unitDir.z == o.unitDir.z
            && seismicEnergyJ == o.seismicEnergyJ && rupturedMassKg == o.rupturedMassKg
            && momentMagnitudeMw == o.momentMagnitudeMw;
    }
};

} // namespace derivean::tectonics
