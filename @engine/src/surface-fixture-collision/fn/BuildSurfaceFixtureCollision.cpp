#include "surface-fixture-collision/fn/BuildSurfaceFixtureCollision.hpp"

#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"

#include <Jolt/Physics/Collision/Shape/ConvexHullShape.h>
#include <Jolt/Physics/Collision/Shape/StaticCompoundShape.h>
#include <stdexcept>

namespace derivean::engine::surfaceExplorer {

JPH::RefConst<JPH::Shape> buildSurfaceFixtureCollision(const SurfaceExplorer& explorer, const SurfaceRelief& relief,
    double radiusMeters, glm::dvec2 originMeters) {
    if (!relief.shearPlacement && !relief.dropPlacement && !relief.stripPlacement) return {};
    const double facing = glm::dot(relief.up, explorer.up);
    if (facing <= 0.0) return {};
    const auto toChart = [&](glm::dvec2 footprintMeters) {
        const auto direction = relief.up + (relief.east * footprintMeters.x + relief.south * footprintMeters.y) / radiusMeters;
        return (radiusMeters / glm::dot(direction, explorer.up)) *
            glm::dvec2{glm::dot(direction, explorer.east), glm::dot(direction, explorer.south)};
    };
    // The local fixtures stay close to the heating site and never reach a distant chart.
    if (glm::length(toChart({}) - originMeters) > 2.0 * reanchorDistanceMeters) return {};
    JPH::StaticCompoundShapeSettings fixtures;
    const auto addBox = [&](const SurfaceVoxelBox& box) {
        JPH::Array<JPH::Vec3> corners;
        corners.reserve(8);
        const auto center = toChart(0.5 * (box.minimumMeters + box.maximumMeters)) - originMeters;
        const double middleHeight = 0.5 * (box.lowerElevationMeters + box.upperElevationMeters);
        for (double south : {box.minimumMeters.y, box.maximumMeters.y}) {
            for (double east : {box.minimumMeters.x, box.maximumMeters.x}) {
                const auto point = toChart({east, south}) - originMeters - center;
                for (double height : {box.lowerElevationMeters, box.upperElevationMeters}) {
                    corners.emplace_back(static_cast<float>(point.x), static_cast<float>(height - middleHeight),
                        static_cast<float>(point.y));
                }
            }
        }
        const auto shape = JPH::ConvexHullShapeSettings(corners, 0.0f).Create();
        if (shape.HasError()) throw std::runtime_error(shape.GetError().c_str());
        fixtures.AddShape({static_cast<float>(center.x), static_cast<float>(middleHeight), static_cast<float>(center.y)},
            JPH::Quat::sIdentity(), shape.Get());
    };
    if (relief.dropPlacement) {
        const auto& placement = *relief.dropPlacement;
        for (const auto& box : buildSurfaceDropBoxes(placement, readSurfaceVoxelBaseElevationMeters(relief, placement.fallingCell))) {
            addBox(box);
        }
    }
    if (relief.shearPlacement) {
        const auto& placement = *relief.shearPlacement;
        const auto [carrier, driven, follower] = buildSurfaceShearBoxes(placement,
            readSurfaceVoxelBaseElevationMeters(relief, placement.initialDrivenCell));
        addBox(driven);
        addBox(follower);
    }
    if (relief.stripPlacement) {
        const auto& placement = *relief.stripPlacement;
        for (const auto& box : buildSurfaceStripBoxes(placement, readSurfaceVoxelBaseElevationMeters(relief, placement.firstStripCell))) {
            addBox(box);
        }
    }
    const auto shape = fixtures.Create();
    if (shape.HasError()) throw std::runtime_error(shape.GetError().c_str());
    return shape.Get();
}

} // namespace derivean::engine::surfaceExplorer
