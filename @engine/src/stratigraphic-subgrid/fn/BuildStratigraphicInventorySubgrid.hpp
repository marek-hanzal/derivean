#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"
#include "stratigraphic-subgrid/schema/StratigraphicInventorySubgrid.hpp"
#include "stratigraphic-subgrid/schema/StratigraphicSubgridBuildParameters.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <span>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::stratigraphicSubgrid {

// Builds a conservative ~2 km regional stratigraphic inventory subgrid around centerOriginDirection from a stopped
// authoritative PlanetColumns snapshot. Preserves exact per-constituent solid + pore-fluid areal mass conservation
// across every represented parent column and horizon, with 1T == NT bitwise determinism on core::WorkQueue.
[[nodiscard]] StratigraphicInventorySubgrid buildRegionalStratigraphicSubgrid(
    const simulation::planetColumns::PlanetColumns& columns, const glm::dvec3& centerOriginDirection,
    const StratigraphicSubgridBuildParameters& parameters = {});

// Builds an exact closed-area subcell partition of each requested parent Voronoi column C such that
// sum_{i in sub(C)} A_i == A_C and sum_{i in sub(C)} m_{c,u,i} A_i == M_{c,u,C} A_C to < 1e-13 relative error
// for every solid constituent c in {0..6} and pore fluid across every active horizon u.
[[nodiscard]] StratigraphicInventorySubgrid buildClosedColumnStratigraphicPartition(
    const simulation::planetColumns::PlanetColumns& columns, std::span<const std::uint32_t> parentColumnIndices,
    double targetSubcellSpacingMeters = defaultSubgridCellSpacingMeters, std::uint64_t worldSeed = defaultSubgridSeed,
    core::WorkQueue* workQueue = nullptr);

} // namespace derivean::engine::stratigraphicSubgrid
