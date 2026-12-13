#pragma once

#include "hydrostatics/fn/Hydrostatics.hpp"
#include "isostasy/fn/ReferenceIsostasy.hpp"
#include "thermal-history/schema/ThermalHistory.hpp"
#include "world-balance/fn/Quantities.hpp"

#include <array>
#include <numeric>
#include <span>

namespace derivean::simulation::planet {

// The checkpoint replay checks the opening against its own source accounts.
// Here a partial interval can only increase the cumulative outward transfer.
[[nodiscard]] inline bool matchesMagmaTransfer(const std::array<world::QuantityCount, 2>& current,
                                               const std::array<world::QuantityCount, 2>& opening,
                                               world::QuantityCount extracted) {
    return extracted >= 0 && current[0] == -extracted && current[1] == extracted && opening[1] >= 0 &&
           opening[1] <= extracted && opening[0] == -opening[1];
}

// The stored displacements are an index into the masses. A balanced
// endpoint alone cannot validate a displaced interface or its anchor.
[[nodiscard]] inline bool matchesSurface(const world::MaterialInventory& inventory, const HydrostaticProfile& profile,
                                         std::span<const world::QuantityCount> changes, const ThermalHistory& history) {
    const auto& grid = *inventory.grid;
    const auto& radii = grid.sphericalRadiiMeters;
    const auto width = grid.totalCellCount;
    const auto base = radii[radii.size() - 3];
    const auto surface = sampleHydrostaticProfile(profile, grid.planetRadiusMeters);
    const auto boundary = sampleHydrostaticProfile(profile, base);
    const auto upper = sampleHydrostaticProfile(profile, std::midpoint(base, grid.planetRadiusMeters));
    const auto lower = sampleHydrostaticProfile(profile, std::midpoint(radii[radii.size() - 4], base));
    if (!surface || !boundary || !upper || !lower) {
        return false;
    }
    const IsostaticProfile reference{grid.planetRadiusMeters,
                                     base,
                                     upper->referenceDensityKilogramsPerCubicMeter,
                                     lower->referenceDensityKilogramsPerCubicMeter,
                                     surface->gravityMetersPerSecondSquared,
                                     boundary->gravityMetersPerSecondSquared};
    const auto& applied = history.appliedSurfaceMassCounts;
    for (std::size_t cell = 0; cell < width; ++cell) {
        const auto shape = [&](world::QuantityCount basal, world::QuantityCount top) {
            return isostaticColumn(reference, grid.cellAreasSquareMeters[cell], world::massKilograms({.mass = basal}),
                                   world::massKilograms({.mass = top}));
        };
        const auto current = shape(changes[cell], changes[width + cell]);
        if (!current || !resolvedRelief(reference, *current) ||
            current->heightMeters != inventory.surfaceDisplacementsMeters[cell] ||
            current->basalDisplacementMeters != inventory.basalDisplacementsMeters[cell]) {
            return false;
        }
        if (!applied.empty()) {
            // The plane scan already checked both opening stocks against zero.
            const auto opening = shape(changes[cell] - applied[cell], changes[width + cell] - applied[width + cell]);
            if (!opening || !resolvedRelief(reference, *opening)) {
                return false;
            }
        }
    }
    return true;
}

} // namespace derivean::simulation::planet
