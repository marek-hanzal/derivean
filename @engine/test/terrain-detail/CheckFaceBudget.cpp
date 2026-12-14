#include "CheckFaceBudget.hpp"
#include "TerrainControls.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "terrain-surface/fn/BuildSurfaceTile.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::engine::test::terrainChecks {
namespace {
double projectedEdge(const camera::FlightView& view, Vector3Double start, Vector3Double end) {
    const auto first = camera::clipPosition(view, start);
    const auto last = camera::clipPosition(view, end);
    const auto inside = [](const auto& clip) {
        return clip && std::abs(clip->coordinateX) <= 1 && std::abs(clip->coordinateY) <= 1 && clip->coordinateZ >= 0 &&
               clip->coordinateZ <= 1;
    };
    if (!inside(first) || !inside(last)) {
        return 0;
    }
    return std::hypot((first->coordinateX - last->coordinateX) * view.viewport.widthPixels / 2,
                      (first->coordinateY - last->coordinateY) * view.viewport.heightPixels / 2);
}

double largestEdge(const camera::FlightView& view, const voxelGrid::Voxel& voxel) {
    double largest = 0;
    for (unsigned face = 0; face < 6; ++face) {
        if ((voxel.exposedFaces & (1U << face)) == 0) {
            continue;
        }
        const auto axis = face / 2;
        const auto normal = world::coordinateAxes[axis];
        const bool positive = (face & 1U) != 0;
        auto corner = voxelGrid::voxelCornerMeters(voxel.index);
        if (positive) {
            corner.*normal += voxelGrid::VoxelEdgeMeters;
        }
        if ((view.eyeMeters.*normal > corner.*normal) != positive) {
            continue;
        }
        for (const auto offset : {1U, 2U}) {
            const auto across = world::coordinateAxes[(axis + offset) % 3];
            const auto other = world::coordinateAxes[(axis + 3 - offset) % 3];
            auto first = corner;
            auto last = corner;
            last.*across += voxelGrid::VoxelEdgeMeters;
            largest = std::max(largest, projectedEdge(view, first, last));
            first.*other += voxelGrid::VoxelEdgeMeters;
            last.*other += voxelGrid::VoxelEdgeMeters;
            largest = std::max(largest, projectedEdge(view, first, last));
        }
    }
    return largest;
}
} // namespace

void checkFaceBudget(const Coverage& coverage, const camera::FlightView& view, voxelGrid::VoxelIndex lower,
                     std::size_t requestedBefore) {
    // Ask S09b directly. This checks geometric resolution before occlusion for a 3 Mi-face prefix.
    const auto tile = checked(terrainDetail::buildSurfaceTile(coverage, lower));
    const auto reference = checked(voxelGrid::buildGeometry(coverage.source.matter, tile.box));
    double largest = 0;
    for (const auto& voxel : reference->voxels) {
        if (voxel.exposedFaces) {
            largest = std::max(largest, largestEdge(view, voxel));
        }
    }
    std::printf("3,145,728 face prefix | %zu tiles before (%lld,%lld,%lld) | largest in-frame facing S09b edge "
                "before occlusion %.6f px\n",
                requestedBefore, static_cast<long long>(lower.coordinateX), static_cast<long long>(lower.coordinateY),
                static_cast<long long>(lower.coordinateZ), largest);
}
} // namespace derivean::engine::test::terrainChecks
