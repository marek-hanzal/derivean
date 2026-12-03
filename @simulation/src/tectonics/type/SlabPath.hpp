#pragma once

#include "petrology/constant/Crust.hpp"
#include "tectonics/type/SlabParcelQueue.hpp"

#include <cstdint>

namespace derivean::tectonics {

struct SlabPath {
    SlabParcelQueue pending;                     // oldest and deepest first
    double signedAttachedKg{};
    double dipRad{petrology::SlabDefaultDipRad}; // dynamic slab dip angle (rad; Lallemand et al. 2005)
    double rollbackPropensity{};                 // 0..1 dimensionless rollback drive (Schellart et al. 2007)
    double rollbackSpeedMPerYr{};                // m/yr seaward trench-retreat speed (Funiciello et al. 2008)

    bool operator==(const SlabPath&) const = default;
};

struct SlabPathContact {
    int32_t donor{};
    int32_t edge{};
    // Carries pending parcels, attached buoyancy, dynamic dip angle, and rollback state
    // (Lallemand et al. 2005; Schellart et al. 2007; Funiciello et al. 2008).
    SlabPath path;

    bool operator==(const SlabPathContact&) const = default;
};

} // namespace derivean::tectonics
