#pragma once

#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-voxel-mesh/schema/SurfaceVoxelFace.hpp"

#include <algorithm>
#include <span>

namespace derivean::render::world {

[[nodiscard]] inline std::span<SurfaceVoxelFace> buildSurfaceVoxelFaces(
    const engine::surfaceExplorer::SurfaceRelief& relief, std::span<SurfaceVoxelFace, maximumSurfaceVoxelFaces> faces) noexcept {
    using namespace engine::surfaceExplorer;
    constexpr int side = ::derivean::simulation::postImpact::postImpactPatchColumnsPerSide;
    const auto width = static_cast<float>(readSurfaceFootprintWidthMeters(relief));
    const auto background = static_cast<float>(surfaceVoxelColumnElevationMeters(relief.reference));
    const float minimum = -0.5f * side * width;
    std::size_t count = 0;
    const auto regionAt = [](int east, int south) {
        if (east < 0 || east >= side || south < 0 || south >= side) return 0;
        return 1 + south * side + east;
    };
    const auto heightAt = [&](int region) {
        return region == 0 ? background : static_cast<float>(surfaceVoxelColumnElevationMeters(
            relief.columns[static_cast<std::size_t>(region - 1)]));
    };
    const auto appendRiser = [&](glm::vec4 bounds, int negativeRegion, int positiveRegion) {
        const float negativeHeight = heightAt(negativeRegion);
        const float positiveHeight = heightAt(positiveRegion);
        if (negativeHeight == positiveHeight) return;
        const bool negativeIsHigher = negativeHeight > positiveHeight;
        faces[count++] = {bounds, {std::min(negativeHeight, positiveHeight), std::max(negativeHeight, positiveHeight),
            negativeIsHigher ? 1.0f : -1.0f, static_cast<float>(negativeIsHigher ? negativeRegion : positiveRegion)}};
    };
    if (relief.columnWidthCells <= 0) return faces.first(0);
    for (int south = 0; south < side; ++south) {
        for (int east = 0; east < side; ++east) {
            const float west = minimum + east * width;
            const float north = minimum + south * width;
            const float farEast = west + width;
            const float farSouth = north + width;
            const int region = regionAt(east, south);
            const float height = heightAt(region);
            if (height != background) {
                faces[count++] = {{west, north, farEast, farSouth}, {height, height, 0.0f, static_cast<float>(region)}};
            }
            // Visit each internal face once, plus exposed faces on the outside of the patch.
            appendRiser({west, north, west, farSouth}, regionAt(east - 1, south), region);
            appendRiser({west, north, farEast, north}, regionAt(east, south - 1), region);
            if (east == side - 1) appendRiser({farEast, north, farEast, farSouth}, region, 0);
            if (south == side - 1) appendRiser({west, farSouth, farEast, farSouth}, region, 0);
        }
    }
    return faces.first(count);
}

} // namespace derivean::render::world
