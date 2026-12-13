#pragma once

#include "mantle-flow/schema/MantleFlow.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-grid/schema/WorldGrid.hpp"

#include <cmath>
#include <cstdint>
#include <optional>

namespace derivean::engine {

[[nodiscard]] inline bool coversMantleGrid(const simulation::planet::MantleFlow& flow,
                                           const world::WorldGrid& grid) noexcept {
    if (grid.sphericalRadiiMeters.size() < 3 || !grid.totalCellCount ||
        grid.cellDirections.size() != grid.totalCellCount || !flow.motions || !flow.responses ||
        !simulation::time::isFiniteSimulationClock(flow.start) ||
        simulation::time::compareSimulationClocks(flow.start, {}) < 0 || !std::isfinite(flow.durationSeconds) ||
        !(flow.durationSeconds > 0.)) {
        return false;
    }
    const auto count = (grid.sphericalRadiiMeters.size() - 2) * grid.totalCellCount;
    return flow.motions->size() == count && flow.responses->size() == count && flow.outwardHeatCounts.size() == count;
}

// A radial cut can cross several moving stocks. Only a column's owner identifies its flow layer.
[[nodiscard]] inline std::optional<std::uint32_t> mantleLayerIndex(const world::WorldGrid& grid,
                                                                   std::uint32_t ownerRadialIndex) noexcept {
    if (grid.sphericalRadiiMeters.size() < 3 || ownerRadialIndex < grid.transitionIntervals) {
        return {};
    }
    const auto layer = ownerRadialIndex - grid.transitionIntervals;
    if (layer >= grid.sphericalRadiiMeters.size() - 2) {
        return {};
    }
    return layer;
}

// Subtract counts before conversion so a small net gain between two large transfers survives.
[[nodiscard]] inline std::optional<double> mixingHeatGainJoules(const simulation::planet::MantleFlow& flow,
                                                                std::size_t cellCount, std::size_t index) noexcept {
    const auto& outward = flow.outwardHeatCounts;
    if (index >= outward.size() || (outward.size() - index <= cellCount && outward[index] != 0)) {
        return {};
    }
    const auto incoming = index >= cellCount ? outward[index - cellCount] : 0;
    world::QuantityCount gain{};
    if (__builtin_sub_overflow(incoming, outward[index], &gain)) {
        return {};
    }
    return world::internalEnergyJoules({.internalEnergy = gain});
}

} // namespace derivean::engine
