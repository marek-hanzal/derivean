#include "terrain-revision/fn/PlanCoverage.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include <algorithm>
#include <numeric>

namespace derivean::engine::terrainDetail {
namespace {
void invalidateContacts(CoveragePlan& plan, const world::MatterSnapshot& matter, std::uint32_t point) {
    if (point >= matter.fields->extents.size()) {
        return;
    }
    const auto bounds = world::volumeBounds(matter.fields->extents[point]);
    for (const auto other : world::closedCandidates(matter, bounds)) {
        if (plan.retain[other] &&
            world::boxesOverlap(bounds, world::volumeBounds(matter.fields->extents[other]), true)) {
            plan.retain[other] = false;
        }
    }
}
} // namespace

std::expected<CoveragePlan, std::string> planCoverage(const world::MatterSnapshot& next, const Coverage* previous,
                                                      std::stop_token cancellation) {
    const auto& current = next.fields->extents;
    const auto previousSize = previous ? previous->source.matter->fields->extents.size() : 0;
    CoveragePlan plan{{}, std::vector<bool>(std::max(previousSize, current.size()), false)};
    if (previous) {
        const auto& before = *previous->source.matter;
        std::vector<std::uint32_t> moved;
        for (std::uint32_t point = 0; point < plan.retain.size(); ++point) {
            if (point < previousSize && point < current.size() &&
                before.fields->extents[point].cornersMeters == current[point].cornersMeters) {
                plan.retain[point] = true;
            } else {
                moved.push_back(point);
            }
        }
        // Changed addresses include insertion, removal and reindexing. A stationary owner can
        // gain or lose exposed area only through contact at one of the two committed endpoints.
        if (moved.size() < plan.retain.size()) {
            for (const auto point : moved) {
                if (cancellation.stop_requested()) {
                    return std::unexpected("Terrain coverage cancelled");
                }
                invalidateContacts(plan, before, point);
                invalidateContacts(plan, next, point);
            }
        }
    }
    for (std::uint32_t point = 0; point < current.size(); ++point) {
        if (!plan.retain[point]) {
            plan.rebuild.push_back(point);
        }
    }
    return plan;
}
} // namespace derivean::engine::terrainDetail
