#pragma once

#include "post-impact-surface-patch/constant/PostImpactPatchLayout.hpp"

#include <glm/vec4.hpp>

namespace derivean::render::world {

// Nine tops and one riser for every internal or exterior grid edge.
inline constexpr std::size_t maximumSurfaceVoxelFaces = ::derivean::simulation::postImpact::postImpactPatchColumnCount +
    2 * ::derivean::simulation::postImpact::postImpactPatchColumnsPerSide * (::derivean::simulation::postImpact::postImpactPatchColumnsPerSide + 1);

inline constexpr std::size_t maximumSurfaceShearFaces = 15;
inline constexpr std::size_t maximumSurfaceDropFaces = 11;
inline constexpr std::size_t maximumSurfaceStripFaces = 16;
inline constexpr float surfaceLiquidFixtureMaterial =
    static_cast<float>(::derivean::simulation::postImpact::postImpactPatchColumnCount + 1);
inline constexpr std::size_t maximumFixtureThermalCells = 16;
inline constexpr float surfaceFixtureCellMaterial = surfaceLiquidFixtureMaterial + 1.0f;
inline constexpr float surfaceFixtureCutawayCellMaterial = surfaceFixtureCellMaterial + maximumFixtureThermalCells;

struct alignas(16) SurfaceVoxelFace {
    glm::vec4 footprintMeters; // Minimum east/south, then maximum east/south.
    glm::vec4 elevationsAndMaterial; // Bottom, top, face direction (0 top, -2 underside, +/-1 wall), material region.
};

static_assert(sizeof(SurfaceVoxelFace) == 32U);

} // namespace derivean::render::world
