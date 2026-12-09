#pragma once

#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] inline SurfaceVoxelColumn makeSurfaceVoxelColumn(
    double volumeChangeCubicMetersPerSquareMeter, double radiusMeters) noexcept {
    // Solve the spherical volume relation without subtracting two Earth-scale radii.
    const double radiusRatio = std::cbrt(1.0 + 3.0 * volumeChangeCubicMetersPerSquareMeter / radiusMeters);
    const double height = 3.0 * volumeChangeCubicMetersPerSquareMeter / (1.0 + radiusRatio * (1.0 + radiusRatio));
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

[[nodiscard]] inline const SurfaceVoxelColumn& readSurfaceVoxelColumn(const SurfaceRelief& relief,
    glm::dvec2 footprintMeters) noexcept {
    const glm::dvec2 cell = glm::floor(footprintMeters * static_cast<double>(surfaceCellsPerMeter));
    const int width = relief.columnWidthCells;
    const int halfWidth = width / 2;
    if (cell.x < -width || cell.x >= width || cell.y < -halfWidth || cell.y >= halfWidth) {
        return relief.reference;
    }
    return cell.x < 0.0 ? relief.west : relief.eastColumn;
}

[[nodiscard]] inline double sampleSurfaceReliefElevationMeters(const SurfaceRelief& relief,
    glm::dvec3 surfaceDirection, double radiusMeters) noexcept {
    const double up = glm::dot(surfaceDirection, relief.up);
    if (up <= 0.0) return surfaceVoxelColumnElevationMeters(relief.reference);
    const glm::dvec2 footprintMeters = radiusMeters / up *
        glm::dvec2{glm::dot(surfaceDirection, relief.east), glm::dot(surfaceDirection, relief.south)};
    return surfaceVoxelColumnElevationMeters(readSurfaceVoxelColumn(relief, footprintMeters));
}

} // namespace derivean::engine::surfaceExplorer
