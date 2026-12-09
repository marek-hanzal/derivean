#pragma once

#include "regional-surface-relief/fn/ReadRegionalSurfaceElevation.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-drop-fixture/fn/BuildSurfaceDropBoxes.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-relief/fn/ComputeRadialSurfaceElevation.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-shear-fixture/fn/BuildSurfaceShearBoxes.hpp"
#include "surface-strip-fixture/fn/BuildSurfaceStripBoxes.hpp"

#include <algorithm>
#include <cmath>
#include <optional>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] inline SurfaceVoxelColumn makeSurfaceVoxelColumn(
    double volumeChangeCubicMetersPerSquareMeter, double radiusMeters) noexcept {
    const double height = computeRadialSurfaceElevationMeters(volumeChangeCubicMetersPerSquareMeter, radiusMeters);
    return {static_cast<std::int32_t>(std::llround(height * surfaceVoxelLayersPerMeter)),
        volumeChangeCubicMetersPerSquareMeter};
}

[[nodiscard]] inline int snapSurfaceFootprintWidthCells(double widthMeters) noexcept {
    // Use an even width so both north and south boundaries fall on voxel faces.
    return 2 * static_cast<int>(std::lround(0.5 * widthMeters * surfaceCellsPerMeter));
}

[[nodiscard]] inline double readSurfaceFootprintWidthMeters(const SurfaceRelief& relief) noexcept {
    return static_cast<double>(relief.columnWidthCells) / surfaceCellsPerMeter;
}

[[nodiscard]] inline double surfaceVoxelColumnElevationMeters(const SurfaceVoxelColumn& column) noexcept {
    return column.topLayer * surfaceVoxelHeightMeters;
}

[[nodiscard]] inline const SurfaceVoxelColumn* findLocalSurfaceVoxelColumn(const SurfaceRelief& relief,
    glm::dvec2 footprintMeters) noexcept {
    using ::derivean::simulation::postImpact::postImpactPatchColumnsPerSide;
    const int width = relief.columnWidthCells;
    if (width <= 0) return nullptr;
    const int halfExtent = postImpactPatchColumnsPerSide * width / 2;
    const glm::dvec2 cells = glm::floor(footprintMeters * static_cast<double>(surfaceCellsPerMeter));
    if (cells.x < -halfExtent || cells.x >= halfExtent || cells.y < -halfExtent || cells.y >= halfExtent) {
        return nullptr;
    }
    const auto column = (glm::ivec2(cells) + halfExtent) / width;
    return &relief.columns[static_cast<std::size_t>(column.y * postImpactPatchColumnsPerSide + column.x)];
}

[[nodiscard]] inline const SurfaceVoxelColumn& readSurfaceVoxelColumn(const SurfaceRelief& relief,
    glm::dvec2 footprintMeters) noexcept {
    const auto* local = findLocalSurfaceVoxelColumn(relief, footprintMeters);
    return local ? *local : relief.reference;
}

[[nodiscard]] inline double readSurfaceVoxelBaseElevationMeters(const SurfaceRelief& relief, glm::ivec2 cell) noexcept {
    return surfaceVoxelColumnElevationMeters(readSurfaceVoxelColumn(relief, readSurfaceVoxelCellCenterMeters(cell)));
}

[[nodiscard]] inline double sampleBaseSurfaceReliefElevationMeters(const SurfaceRelief& relief,
    glm::dvec3 surfaceDirection, double radiusMeters,
    std::optional<glm::dvec3> regionalVoxelDirection = std::nullopt) noexcept {
    const double up = glm::dot(surfaceDirection, relief.up);
    const auto regionalElevation = [&] {
        return relief.regions ? readRegionalSurfaceElevationMeters(*relief.regions,
            regionalVoxelDirection.value_or(surfaceDirection), radiusMeters) : surfaceVoxelColumnElevationMeters(relief.reference);
    };
    if (up <= 0.0) return regionalElevation();
    const glm::dvec2 footprintMeters = radiusMeters / up *
        glm::dvec2{glm::dot(surfaceDirection, relief.east), glm::dot(surfaceDirection, relief.south)};
    const auto* local = findLocalSurfaceVoxelColumn(relief, footprintMeters);
    return local ? surfaceVoxelColumnElevationMeters(*local) : regionalElevation();
}

[[nodiscard]] inline double sampleSurfaceReliefElevationMeters(const SurfaceRelief& relief,
    glm::dvec3 surfaceDirection, double radiusMeters,
    std::optional<glm::dvec3> regionalVoxelDirection = std::nullopt) noexcept {
    double ground = sampleBaseSurfaceReliefElevationMeters(relief, surfaceDirection, radiusMeters, regionalVoxelDirection);
    if (!relief.shearPlacement && !relief.dropPlacement && !relief.stripPlacement) return ground;
    const double up = glm::dot(surfaceDirection, relief.up);
    if (up <= 0.0) return ground;
    const glm::dvec2 footprintMeters = radiusMeters / up *
        glm::dvec2{glm::dot(surfaceDirection, relief.east), glm::dot(surfaceDirection, relief.south)};
    if (relief.shearPlacement) {
        const auto& placement = *relief.shearPlacement;
        const auto [carrier, driven, follower] = buildSurfaceShearBoxes(placement,
            readSurfaceVoxelBaseElevationMeters(relief, placement.initialDrivenCell));
        if (footprintContains(driven, footprintMeters) || footprintContains(follower, footprintMeters)) {
            ground = std::max(ground, driven.upperElevationMeters);
        }
    }
    if (relief.dropPlacement) {
        const auto& placement = *relief.dropPlacement;
        for (const auto& box : buildSurfaceDropBoxes(placement, readSurfaceVoxelBaseElevationMeters(relief, placement.fallingCell))) {
            if (footprintContains(box, footprintMeters)) ground = std::max(ground, box.upperElevationMeters);
        }
    }
    if (relief.stripPlacement) {
        const auto& placement = *relief.stripPlacement;
        const double base = readSurfaceVoxelBaseElevationMeters(relief, placement.firstStripCell);
        for (const auto& box : buildSurfaceStripBoxes(placement, base)) {
            if (footprintContains(box, footprintMeters)) ground = std::max(ground, box.upperElevationMeters);
        }
    }
    return ground;
}

} // namespace derivean::engine::surfaceExplorer
