#pragma once

#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-voxel-mesh/schema/SurfaceVoxelFace.hpp"

#include <algorithm>
#include <span>

namespace derivean::render::world {

// Merge coplanar faces of the uniform cells within each footprint. The two
// rectangles have two top faces and seven possible exterior or shared risers.
[[nodiscard]] inline std::span<SurfaceVoxelFace> buildSurfaceVoxelFaces(
    const engine::surfaceExplorer::SurfaceRelief& relief, std::span<SurfaceVoxelFace, 9> faces) noexcept {
    using namespace engine::surfaceExplorer;
    const auto width = static_cast<float>(readSurfaceFootprintWidthMeters(relief));
    const float half = 0.5f * width;
    const auto background = static_cast<float>(surfaceVoxelColumnElevationMeters(relief.reference));
    const auto west = static_cast<float>(surfaceVoxelColumnElevationMeters(relief.west));
    const auto east = static_cast<float>(surfaceVoxelColumnElevationMeters(relief.eastColumn));
    std::size_t count = 0;
    const auto appendTop = [&](glm::vec4 bounds, float height, float material) {
        if (height != background) faces[count++] = {bounds, {height, height, 0.0f, material}};
    };
    const auto appendRiser = [&](glm::vec4 bounds,
        float negativeHeight, float positiveHeight, float negativeMaterial, float positiveMaterial) {
        if (negativeHeight == positiveHeight) return;
        const bool negativeIsHigher = negativeHeight > positiveHeight;
        faces[count++] = {bounds, {std::min(negativeHeight, positiveHeight), std::max(negativeHeight, positiveHeight),
            negativeIsHigher ? 1.0f : -1.0f, negativeIsHigher ? negativeMaterial : positiveMaterial}};
    };
    if (relief.columnWidthCells <= 0) return faces.first(0);
    appendTop({-width, -half, 0.0f, half}, west, 1.0f);
    appendTop({0.0f, -half, width, half}, east, 2.0f);
    appendRiser({-width, -half, -width, half}, background, west, 0.0f, 1.0f);
    appendRiser({0.0f, -half, 0.0f, half}, west, east, 1.0f, 2.0f);
    appendRiser({width, -half, width, half}, east, background, 2.0f, 0.0f);
    appendRiser({-width, -half, 0.0f, -half}, background, west, 0.0f, 1.0f);
    appendRiser({0.0f, -half, width, -half}, background, east, 0.0f, 2.0f);
    appendRiser({-width, half, 0.0f, half}, west, background, 1.0f, 0.0f);
    appendRiser({0.0f, half, width, half}, east, background, 2.0f, 0.0f);
    return faces.first(count);
}

} // namespace derivean::render::world
