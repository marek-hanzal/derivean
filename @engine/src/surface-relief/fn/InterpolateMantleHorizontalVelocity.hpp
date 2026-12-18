#pragma once

#include "crustal-tectonics/schema/TectonicSurfaceState.hpp"
#include "spherical-multigrid/schema/SphericalGridHierarchy.hpp"
#include "surface-relief/fn/EvaluateVoronoiTangentGradient.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <span>
#include <utility>
#include <vector>

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] inline bool hasValidMantleHorizontalVelocityField(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
    const world::voronoiSphere::VoronoiSphereGrid& mantleGrid,
    const simulation::sphericalMultigrid::MantleToSurfaceGridMapping* mantleMapping,
    const simulation::crustalTectonics::TectonicSurfaceState* tectonicSurface) noexcept {
    const std::size_t surfaceCellCount = surfaceGrid.totalCellCount;
    const std::size_t mantleColumnCount = mantleGrid.totalCellCount;
    if (surfaceCellCount == 0U || mantleColumnCount == 0U || tectonicSurface == nullptr ||
        tectonicSurface->mantleHorizontalVelocityEastMetersPerSecond.size() != mantleColumnCount ||
        tectonicSurface->mantleHorizontalVelocityNorthMetersPerSecond.size() != mantleColumnCount) {
        return false;
    }
    const bool hasMatchingMapping = mantleMapping != nullptr && mantleMapping->surfaceCellCount == surfaceCellCount &&
                                    mantleMapping->mantleColumnCount == mantleColumnCount &&
                                    mantleMapping->barycentricMantleColumns.size() == surfaceCellCount &&
                                    mantleMapping->barycentricMantleWeights.size() == surfaceCellCount;
    return hasMatchingMapping || surfaceCellCount == mantleColumnCount;
}

[[nodiscard]] inline bool usesBarycentricMantleVelocityMapping(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
    const world::voronoiSphere::VoronoiSphereGrid& mantleGrid,
    const simulation::sphericalMultigrid::MantleToSurfaceGridMapping* mantleMapping) noexcept {
    const std::size_t surfaceCellCount = surfaceGrid.totalCellCount;
    const std::size_t mantleColumnCount = mantleGrid.totalCellCount;
    return mantleMapping != nullptr && mantleMapping->surfaceCellCount == surfaceCellCount &&
           mantleMapping->mantleColumnCount == mantleColumnCount &&
           mantleMapping->barycentricMantleColumns.size() == surfaceCellCount &&
           mantleMapping->barycentricMantleWeights.size() == surfaceCellCount;
}

// Reconstructs authoritative 3D Cartesian upper-mantle tangent velocities once per L_mantle column so barycentric
// interpolation onto L_surface remains pole-safe (no coordinate-basis rotation discontinuity near +/-90 deg latitude).
[[nodiscard]] inline std::vector<glm::dvec3> reconstructMantleColumnVelocityVectors3D(
    const world::voronoiSphere::VoronoiSphereGrid& mantleGrid,
    const simulation::crustalTectonics::TectonicSurfaceState& tectonicSurface) {
    const std::size_t mantleColumnCount = mantleGrid.totalCellCount;
    std::vector<glm::dvec3> mantleVelocityVectors(mantleColumnCount, glm::dvec3{0.0});
    for (std::size_t columnIndex = 0U; columnIndex < mantleColumnCount; ++columnIndex) {
        const float rawEast = tectonicSurface.mantleHorizontalVelocityEastMetersPerSecond[columnIndex];
        const float rawNorth = tectonicSurface.mantleHorizontalVelocityNorthMetersPerSecond[columnIndex];
        const double eastMetersPerSecond = std::isfinite(rawEast) ? static_cast<double>(rawEast) : 0.0;
        const double northMetersPerSecond = std::isfinite(rawNorth) ? static_cast<double>(rawNorth) : 0.0;
        if (eastMetersPerSecond == 0.0 && northMetersPerSecond == 0.0) {
            continue;
        }
        mantleVelocityVectors[columnIndex] =
            eastMetersPerSecond * toDoubleVector3(mantleGrid.cellEastTangents[columnIndex]) +
            northMetersPerSecond * toDoubleVector3(mantleGrid.cellNorthTangents[columnIndex]);
    }
    return mantleVelocityVectors;
}

[[nodiscard]] inline std::pair<float, float> evaluateMappedMantleVelocityEastNorthAtSurfaceCell(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, std::span<const glm::dvec3> mantleVelocityVectors,
    const simulation::sphericalMultigrid::MantleToSurfaceGridMapping& mantleMapping,
    std::size_t surfaceCellIndex) noexcept {
    const auto& stencilColumns = mantleMapping.barycentricMantleColumns[surfaceCellIndex];
    const auto& stencilWeights = mantleMapping.barycentricMantleWeights[surfaceCellIndex];
    glm::dvec3 blendedVelocity{0.0};
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const std::uint32_t columnIndex = stencilColumns[corner];
        if (columnIndex < mantleVelocityVectors.size()) {
            blendedVelocity += stencilWeights[corner] * mantleVelocityVectors[columnIndex];
        }
    }
    const glm::dvec3 normalUnit = toDoubleVector3(surfaceGrid.cellDirections[surfaceCellIndex]);
    const glm::dvec3 tangentVelocity = blendedVelocity - normalUnit * glm::dot(blendedVelocity, normalUnit);
    const glm::dvec3 eastUnit = toDoubleVector3(surfaceGrid.cellEastTangents[surfaceCellIndex]);
    const glm::dvec3 northUnit = toDoubleVector3(surfaceGrid.cellNorthTangents[surfaceCellIndex]);
    return {
        static_cast<float>(glm::dot(tangentVelocity, eastUnit)),
        static_cast<float>(glm::dot(tangentVelocity, northUnit)),
    };
}

} // namespace derivean::engine::surfaceExplorer
