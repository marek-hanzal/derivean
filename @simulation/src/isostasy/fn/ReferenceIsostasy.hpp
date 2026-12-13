#pragma once

#include "isostasy/fn/Isostasy.hpp"
#include "mantle-transport/schema/MantleNetwork.hpp"
#include "world-grid/schema/WorldGrid.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::planet {

struct PlanetMaterials;
struct SilicateColumnState;

// Reconstruct both interfaces from the exact anchor stocks, including at a closed checkpoint.
[[nodiscard]] bool restoreSurfaceColumns(const PlanetMaterials& materials, SilicateColumnState& columns);

// The last interval is vacuum. Use the same radii as initial mass allocation.
[[nodiscard]] inline IsostaticProfile referenceIsostasy(const world::WorldGrid& grid, const MantleNetwork& network) {
    return {grid.planetRadiusMeters,
            grid.sphericalRadiiMeters[grid.sphericalRadiiMeters.size() - 3],
            network.densityKilogramsPerCubicMeter,
            network.basalDensityKilogramsPerCubicMeter,
            network.gravityMetersPerSecondSquared,
            network.basalGravityMetersPerSecondSquared};
}

// Stay within the fixed reference mesh used for transport and small-relief
// pressure gradients. Leave at least half the reference rock between cuts.
[[nodiscard]] inline bool resolvedRelief(const IsostaticProfile& profile, const IsostaticColumn& column) {
    const auto thickness = profile.surfaceRadiusMeters - profile.basalRadiusMeters;
    return 2. * std::max({std::abs(column.heightMeters), std::abs(column.basalDisplacementMeters),
                          std::abs(column.heightMeters - column.basalDisplacementMeters)}) <=
           thickness;
}

} // namespace derivean::simulation::planet
