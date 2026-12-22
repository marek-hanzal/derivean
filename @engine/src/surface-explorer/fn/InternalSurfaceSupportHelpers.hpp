#pragma once

#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-player-collision/constant/SurfacePlayerCollisionSettings.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"

#include <glm/common.hpp>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer::detail {

inline constexpr double surfaceFootprintReachMeters =
    surfacePlayerRadiusMeters + surfacePlayerSkinMeters - surfacePlayerContactToleranceMeters;
inline constexpr int surfaceFootprintExtentCells =
    1 + static_cast<int>(surfaceFootprintReachMeters * surfaceCellsPerMeter);
inline constexpr int surfaceFootprintWidthCells = 2 * surfaceFootprintExtentCells + 1;

[[nodiscard]] glm::ivec2 computeSurfaceFootCell(const SurfaceExplorer& explorer, double radiusMeters) noexcept;

[[nodiscard]] glm::dvec3 computeSurfaceColumnDirection(const SurfaceExplorer& explorer, double radiusMeters,
                                                       glm::ivec2 cell) noexcept;

[[nodiscard]] inline double readSurfaceSupportElevationMeters(const SurfaceVoxelColumn& column,
                                                              bool insideGap) noexcept {
    return insideGap && hasSurfaceGap(column) ? column.floorLayer * surfaceVoxelHeightMeters
                                              : surfaceVoxelColumnElevationMeters(column);
}

[[nodiscard]] inline double computeHighestFeetInSurfaceGapMeters(const SurfaceVoxelColumn& column) noexcept {
    return column.ceilingLayer * surfaceVoxelHeightMeters - surfacePlayerClearanceMeters;
}

template <typename Visit>
void visitSurfaceFootprint(const SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief& relief,
                           Visit visit) noexcept {
    constexpr double spacing = 1.0 / surfaceCellsPerMeter;
    const auto center = computeSurfaceFootCell(explorer, radiusMeters);
    for (int south = -surfaceFootprintExtentCells; south <= surfaceFootprintExtentCells; ++south) {
        for (int east = -surfaceFootprintExtentCells; east <= surfaceFootprintExtentCells; ++east) {
            const auto cell = center + glm::ivec2{east, south};
            const auto corner = glm::dvec2(cell) * spacing;
            const auto offset = explorer.chartMeters - glm::clamp(explorer.chartMeters, corner, corner + spacing);
            if (glm::dot(offset, offset) < surfaceFootprintReachMeters * surfaceFootprintReachMeters) {
                const auto direction = computeSurfaceColumnDirection(explorer, radiusMeters, cell);
                visit(direction, sampleSurfaceVoxelColumn(relief, direction));
            }
        }
    }
}

[[nodiscard]] double fitSurfaceFeetElevationMeters(const SurfaceExplorer& explorer, double radiusMeters,
                                                   const SurfaceRelief& relief, double requestedMeters,
                                                   const SurfaceRelief* previous = nullptr) noexcept;

} // namespace derivean::engine::surfaceExplorer::detail
