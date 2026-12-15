#pragma once

#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/schema/SurfaceMaterialSample.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <limits>

namespace derivean::engine::surfaceExplorer {

inline constexpr std::uint32_t invalidDelaunayTriangleHint = std::numeric_limits<std::uint32_t>::max();

[[nodiscard]] inline glm::dvec2 readSurfaceVoxelCellCenterMeters(glm::ivec2 cell) noexcept {
    return (glm::dvec2{cell} + 0.5) / static_cast<double>(surfaceCellsPerMeter);
}

[[nodiscard]] inline float readPlanetaryCellTemperatureKelvin(const PlanetarySurfaceRelief& relief,
                                                              std::size_t cellIndex) noexcept {
    return cellIndex < relief.cellSurfaceTemperaturesKelvin.size() ? relief.cellSurfaceTemperaturesKelvin[cellIndex]
                                                                   : 0.0f;
}

[[nodiscard]] inline glm::vec3 readPlanetaryCellMatteAlbedoRgb(const PlanetarySurfaceRelief& relief,
                                                               std::size_t cellIndex) noexcept {
    return cellIndex < relief.cellMatteAlbedoRgb.size() ? relief.cellMatteAlbedoRgb[cellIndex]
                                                        : defaultMatteSurfaceAlbedoRgb;
}

// Samples Voronoi/Delaunay surface elevation, temperature, and strictly matte diffuse albedo.
// Smooth barycentric interpolation across the dual Delaunay triangle produces organic 0.125 m
// voxel slopes while honoring every committed Voronoi column radius and material composition.
[[nodiscard]] inline SurfaceMaterialSample samplePlanetarySurfaceWithHint(
    const PlanetarySurfaceRelief& relief, glm::dvec3 surfaceDirection, std::uint32_t& hintTriangleIndex,
    double* continuousElevationOut = nullptr) noexcept {
    SurfaceMaterialSample sample{};
    if (!hasValidPlanetarySurfaceRelief(relief)) {
        if (continuousElevationOut != nullptr) {
            *continuousElevationOut = 0.0;
        }
        return sample;
    }
    const core::Vector3Double direction{surfaceDirection.x, surfaceDirection.y, surfaceDirection.z};
    const auto location =
        world::voronoiSphere::locateDelaunayBarycentricWithHint(*relief.grid, direction, hintTriangleIndex);
    sample.nearestColumnIndex = location.nearestCellIndex;
    sample.triangleIndex = location.triangleIndex;

    if (!relief.interpolateDelaunay) {
        const std::size_t cellIndex = location.nearestCellIndex;
        sample.column = relief.cellColumns[cellIndex];
        sample.surfaceTemperatureKelvin = readPlanetaryCellTemperatureKelvin(relief, cellIndex);
        sample.matteAlbedoRgb = readPlanetaryCellMatteAlbedoRgb(relief, cellIndex);
        if (continuousElevationOut != nullptr) {
            *continuousElevationOut = relief.cellElevationsMeters[cellIndex];
        }
        return sample;
    }

    const auto firstVertexIndex = location.vertexCellIndices[0];
    const auto secondVertexIndex = location.vertexCellIndices[1];
    const auto thirdVertexIndex = location.vertexCellIndices[2];
    const double firstWeight = location.barycentricWeights[0];
    const double secondWeight = location.barycentricWeights[1];
    const double thirdWeight = location.barycentricWeights[2];

    const double elevationMeters = firstWeight * relief.cellElevationsMeters[firstVertexIndex] +
                                   secondWeight * relief.cellElevationsMeters[secondVertexIndex] +
                                   thirdWeight * relief.cellElevationsMeters[thirdVertexIndex];
    if (continuousElevationOut != nullptr) {
        *continuousElevationOut = elevationMeters;
    }
    sample.column = makeSurfaceVoxelColumn(elevationMeters);

    if (relief.hasSurfaceGaps) {
        const auto& nearestColumn = relief.cellColumns[location.nearestCellIndex];
        if (hasSurfaceGap(nearestColumn) && nearestColumn.ceilingLayer < sample.column.topLayer) {
            sample.column.floorLayer = nearestColumn.floorLayer;
            sample.column.ceilingLayer = nearestColumn.ceilingLayer;
        }
    }

    if (!relief.cellSurfaceTemperaturesKelvin.empty()) {
        sample.surfaceTemperatureKelvin = static_cast<float>(
            firstWeight * static_cast<double>(relief.cellSurfaceTemperaturesKelvin[firstVertexIndex]) +
            secondWeight * static_cast<double>(relief.cellSurfaceTemperaturesKelvin[secondVertexIndex]) +
            thirdWeight * static_cast<double>(relief.cellSurfaceTemperaturesKelvin[thirdVertexIndex]));
    }
    if (!relief.cellMatteAlbedoRgb.empty()) {
        sample.matteAlbedoRgb = static_cast<float>(firstWeight) * relief.cellMatteAlbedoRgb[firstVertexIndex] +
                                static_cast<float>(secondWeight) * relief.cellMatteAlbedoRgb[secondVertexIndex] +
                                static_cast<float>(thirdWeight) * relief.cellMatteAlbedoRgb[thirdVertexIndex];
    }
    return sample;
}

[[nodiscard]] inline SurfaceVoxelColumn readPlanetarySurfaceVoxelColumn(const PlanetarySurfaceRelief& relief,
                                                                        glm::dvec3 surfaceDirection) noexcept {
    if (!hasValidPlanetarySurfaceRelief(relief)) {
        return {};
    }
    if (relief.isUniformElevation) {
        return relief.cellColumns.front();
    }
    std::uint32_t hint = invalidDelaunayTriangleHint;
    return samplePlanetarySurfaceWithHint(relief, surfaceDirection, hint).column;
}

[[nodiscard]] inline double readPlanetarySurfaceElevationMeters(const PlanetarySurfaceRelief& relief,
                                                                glm::dvec3 surfaceDirection) noexcept {
    return surfaceVoxelColumnElevationMeters(readPlanetarySurfaceVoxelColumn(relief, surfaceDirection));
}

[[nodiscard]] inline SurfaceMaterialSample sampleSurfaceReliefWithHint(
    const SurfaceRelief& relief, glm::dvec3 surfaceDirection, std::uint32_t& hintTriangleIndex,
    double* continuousElevationOut = nullptr) noexcept {
    double elevationMeters = surfaceVoxelColumnElevationMeters(relief.reference);
    SurfaceMaterialSample sample{
        .column = relief.reference,
        .surfaceTemperatureKelvin = 0.0f,
        .matteAlbedoRgb = defaultMatteSurfaceAlbedoRgb,
    };
    if (relief.planetaryCells && hasValidPlanetarySurfaceRelief(*relief.planetaryCells)) {
        sample = samplePlanetarySurfaceWithHint(*relief.planetaryCells, surfaceDirection, hintTriangleIndex,
                                                &elevationMeters);
    }
    if (relief.localFlow && hasValidLocalSurfaceFlowSnapshot(*relief.localFlow)) {
        double blendedElevation = elevationMeters;
        float blendedTemperature = sample.surfaceTemperatureKelvin;
        glm::vec3 blendedAlbedo = sample.matteAlbedoRgb;
        if (sampleLocalSurfaceFlowOverlay(*relief.localFlow, surfaceDirection, elevationMeters,
                                          sample.surfaceTemperatureKelvin, sample.matteAlbedoRgb, blendedElevation,
                                          blendedTemperature, blendedAlbedo)) {
            elevationMeters = blendedElevation;
            sample.column = makeSurfaceVoxelColumn(elevationMeters);
            sample.surfaceTemperatureKelvin = blendedTemperature;
            sample.matteAlbedoRgb = blendedAlbedo;
        }
    }
    if (continuousElevationOut != nullptr) {
        *continuousElevationOut = elevationMeters;
    }
    return sample;
}

[[nodiscard]] inline SurfaceVoxelColumn sampleSurfaceVoxelColumn(const SurfaceRelief& relief,
                                                                 glm::dvec3 surfaceDirection) noexcept {
    if (relief.localFlow && hasValidLocalSurfaceFlowSnapshot(*relief.localFlow)) {
        std::uint32_t hint = invalidDelaunayTriangleHint;
        return sampleSurfaceReliefWithHint(relief, surfaceDirection, hint).column;
    }
    return relief.planetaryCells && hasValidPlanetarySurfaceRelief(*relief.planetaryCells)
               ? readPlanetarySurfaceVoxelColumn(*relief.planetaryCells, surfaceDirection)
               : relief.reference;
}

[[nodiscard]] inline double sampleSurfaceReliefElevationMeters(const SurfaceRelief& relief, glm::dvec3 surfaceDirection,
                                                               double /*radiusMeters*/ = 0.0) noexcept {
    return surfaceVoxelColumnElevationMeters(sampleSurfaceVoxelColumn(relief, surfaceDirection));
}

} // namespace derivean::engine::surfaceExplorer
