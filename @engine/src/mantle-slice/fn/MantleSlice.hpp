#pragma once

#include "mantle-flow/schema/MantleFlow.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-volume/fn/Volume.hpp"

#include <cmath>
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

// All mantle interfaces are spherical. Use the same boundary ownership and roundoff as the volume probe.
[[nodiscard]] inline std::optional<std::size_t> mantleLayerOffset(const world::WorldGrid& grid, double depthMeters) {
    if (grid.sphericalRadiiMeters.size() < 3 || grid.cellDirections.empty()) {
        return {};
    }
    const auto sample = world::sampleVolume(grid, {}, grid.cellDirections.front(), depthMeters);
    if (!sample || sample->address.block == world::centerBlock || sample->address.root[2] < grid.transitionIntervals) {
        return {};
    }
    const std::size_t layer = sample->address.root[2] - grid.transitionIntervals;
    if (layer >= grid.sphericalRadiiMeters.size() - 2) {
        return {};
    }
    return layer * grid.totalCellCount;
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
