#include "voxel-stream/fn/PlanFlightRegions.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "voxel-grid/constant/VoxelScale.hpp"
#include "voxel-stream/constant/RegionBudget.hpp"
#include "voxel-stream/fn/RegionCoordinates.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::engine::voxelStream {
namespace {
constexpr double edgeMeters = voxelGrid::RegionEdgeVoxels * voxelGrid::VoxelEdgeMeters;

world::Vector3Double centerMeters(RegionCoordinate region) {
    return {(static_cast<double>(region.coordinateX) + 0.5) * edgeMeters,
            (static_cast<double>(region.coordinateY) + 0.5) * edgeMeters,
            (static_cast<double>(region.coordinateZ) + 0.5) * edgeMeters};
}

int direction(double component) {
    return (component > 0) - (component < 0);
}
} // namespace

std::expected<RegionPlan, std::string> planFlightRegions(std::span<const RegionCoordinate> visible,
                                                         world::Vector3Double eyeMeters,
                                                         world::Vector3Double displacementMeters) {
    if (visible.size() > maximumRequestedRegions || !regionContaining(eyeMeters) ||
        !world::finitePosition(displacementMeters)) {
        return std::unexpected("Invalid flight position, displacement or native region count");
    }
    RegionPlan plan;
    plan.visible.assign(visible.begin(), visible.end());
    std::ranges::sort(plan.visible);
    if (std::ranges::adjacent_find(plan.visible) != plan.visible.end()) {
        return std::unexpected("Repeated native region in flight plan");
    }
    const double scale = std::max({std::abs(displacementMeters.coordinateX), std::abs(displacementMeters.coordinateY),
                                   std::abs(displacementMeters.coordinateZ)});
    world::Vector3Double advance{};
    if (scale > 0) {
        advance = {displacementMeters.coordinateX / scale, displacementMeters.coordinateY / scale,
                   displacementMeters.coordinateZ / scale};
    }
    for (const auto region : plan.visible) {
        if (!regionBox(region)) {
            return std::unexpected("Native flight region outside the voxel grid");
        }
        // Traverse one region along the dominant axis. Include the adjoining faces on diagonal crossings.
        for (const auto horizontal : {0, direction(advance.coordinateX)}) {
            for (const auto vertical : {0, direction(advance.coordinateY)}) {
                for (const auto depth : {0, direction(advance.coordinateZ)}) {
                    const RegionCoordinate next{region.coordinateX + horizontal, region.coordinateY + vertical,
                                                region.coordinateZ + depth};
                    if (next != region && !std::ranges::binary_search(plan.visible, next) && regionBox(next)) {
                        plan.ahead.push_back(next);
                    }
                }
            }
        }
    }
    std::ranges::sort(plan.ahead);
    plan.ahead.erase(std::ranges::unique(plan.ahead).begin(), plan.ahead.end());
    const auto target = world::addVectors(eyeMeters, world::scaleVector(advance, edgeMeters));
    const auto priority = [target](RegionCoordinate region) {
        return std::pair{world::computeVectorLengthSquared(world::subtractVectors(centerMeters(region), target)),
                         region};
    };
    std::ranges::sort(plan.visible, {}, priority);
    std::ranges::sort(plan.ahead, {}, priority);
    if (plan.ahead.size() > maximumAheadRegions) {
        plan.ahead.resize(maximumAheadRegions);
    }
    return plan;
}
} // namespace derivean::engine::voxelStream
