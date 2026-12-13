#pragma once

#include "mantle-flow/schema/MantleEdge.hpp"
#include "mantle-flow/schema/MantleMotion.hpp"
#include "mantle-flow/schema/MantleResponse.hpp"
#include "world-grid/schema/WorldGrid.hpp"

#include <memory>
#include <optional>
#include <span>
#include <vector>

namespace derivean::simulation::planet {

struct MantleCirculationGeometry;

// Each edge once, in cell and side order, from the smaller cell index to the larger.
// The result owns all geometric data needed for repeated intervals.
[[nodiscard]] std::shared_ptr<const MantleCirculationGeometry> prepareMantleCirculation(
    const world::WorldGrid& grid, std::span<const MantleEdge> edges);

// One signed rate per loop, indexed by lower layer * edge count + edge.
// Positive goes up the first column and returns down the second. Use reference
// density for inertia and head. The optional upper resistance has one entry
// per edge of the top layer. Discard both outputs on failure.
[[nodiscard]] bool mantleLoopRates(const MantleCirculationGeometry& geometry, std::span<const MantleResponse> responses,
                                   std::span<double> volumeRatesCubicMetersPerSecond,
                                   std::span<double> upperResistancePascalsPerVolumeRate = {});

// Unrefined silicate layers from the core outwards, indexed by layer * totalCellCount + surface cell.
[[nodiscard]] std::optional<std::vector<MantleMotion>> mantleCirculation(const world::WorldGrid& grid,
                                                                         std::span<const MantleResponse> responses);

} // namespace derivean::simulation::planet
