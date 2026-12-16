#pragma once

#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateUnifiedCrustalPoint.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/schema/SurfaceMaterialSample.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <glm/common.hpp>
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

// Samples unified authoritative Voronoi/Delaunay surface elevation, radiating skin temperature, physical impact
// craters (40 m - 300 km), dry nonlinear hillslope relief, and 4-layer 6-rock optical matte diffuse stratigraphy.
// Zero FaultRegime branching, zero procedural noise, zero cosmetic albedo ceiling.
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

    const std::array<double, 3U> vertexElevations{
        relief.cellElevationsMeters[firstVertexIndex],
        relief.cellElevationsMeters[secondVertexIndex],
        relief.cellElevationsMeters[thirdVertexIndex],
    };
    const std::array<double, 3U> vertexDamages =
        relief.hasPlasticDamage
            ? std::array<double, 3U>{static_cast<double>(relief.cellPlasticDamages[firstVertexIndex]),
                                     static_cast<double>(relief.cellPlasticDamages[secondVertexIndex]),
                                     static_cast<double>(relief.cellPlasticDamages[thirdVertexIndex])}
            : std::array<double, 3U>{0.0, 0.0, 0.0};
    const std::array<double, 3U> vertexHorizons =
        relief.hasStratigraphy ? std::array<double, 3U>{relief.cellHorizonElevationsMeters[firstVertexIndex],
                                                        relief.cellHorizonElevationsMeters[secondVertexIndex],
                                                        relief.cellHorizonElevationsMeters[thirdVertexIndex]}
                               : vertexElevations;
    const bool hasSlopes = relief.cellSlopeMagnitudes.size() == relief.cellElevationsMeters.size();
    const std::array<double, 3U> vertexSlopes =
        hasSlopes ? std::array<double, 3U>{static_cast<double>(relief.cellSlopeMagnitudes[firstVertexIndex]),
                                           static_cast<double>(relief.cellSlopeMagnitudes[secondVertexIndex]),
                                           static_cast<double>(relief.cellSlopeMagnitudes[thirdVertexIndex])}
                  : std::array<double, 3U>{0.0, 0.0, 0.0};
    const std::array<CellStratigraphySummary, 3U> vertexStratigraphy =
        relief.hasStratigraphy ? std::array<CellStratigraphySummary, 3U>{relief.cellStratigraphy[firstVertexIndex],
                                                                         relief.cellStratigraphy[secondVertexIndex],
                                                                         relief.cellStratigraphy[thirdVertexIndex]}
                               : std::array<CellStratigraphySummary, 3U>{};

    float surfaceTemperatureKelvin = 0.0f;
    if (!relief.cellSurfaceTemperaturesKelvin.empty()) {
        surfaceTemperatureKelvin = static_cast<float>(
            firstWeight * static_cast<double>(relief.cellSurfaceTemperaturesKelvin[firstVertexIndex]) +
            secondWeight * static_cast<double>(relief.cellSurfaceTemperaturesKelvin[secondVertexIndex]) +
            thirdWeight * static_cast<double>(relief.cellSurfaceTemperaturesKelvin[thirdVertexIndex]));
    }

    const glm::vec3 fallbackAlbedo =
        !relief.cellMatteAlbedoRgb.empty()
            ? (static_cast<float>(firstWeight) * relief.cellMatteAlbedoRgb[firstVertexIndex] +
               static_cast<float>(secondWeight) * relief.cellMatteAlbedoRgb[secondVertexIndex] +
               static_cast<float>(thirdWeight) * relief.cellMatteAlbedoRgb[thirdVertexIndex])
            : defaultMatteSurfaceAlbedoRgb;

    const auto evaluated = evaluateUnifiedCrustalSurfacePoint(
        *relief.grid, direction, location.nearestCellIndex, vertexElevations, vertexDamages, vertexHorizons,
        vertexSlopes, vertexStratigraphy, location.barycentricWeights, relief.characteristicCellSpacingMeters,
        relief.hasPlasticDamage, relief.hasStratigraphy, surfaceTemperatureKelvin, fallbackAlbedo,
        relief.impactCatalog.get(), relief.impactSpatialIndex.get());

    if (continuousElevationOut != nullptr) {
        *continuousElevationOut = evaluated.elevationMeters;
    }
    sample.column = makeSurfaceVoxelColumn(evaluated.elevationMeters);
    sample.surfaceTemperatureKelvin = surfaceTemperatureKelvin;
    sample.matteAlbedoRgb = evaluated.matteAlbedoRgb;
    sample.stratigraphy = evaluated.stratigraphy;

    if (relief.hasSurfaceGaps) {
        const auto& nearestColumn = relief.cellColumns[location.nearestCellIndex];
        if (hasSurfaceGap(nearestColumn) && nearestColumn.ceilingLayer < sample.column.topLayer) {
            sample.column.floorLayer = nearestColumn.floorLayer;
            sample.column.ceilingLayer = nearestColumn.ceilingLayer;
        }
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
        sample.surfaceTemperatureKelvin =
            evaluateAmbientQuiescentSkinTemperatureKelvin(*relief.localFlow, sample.surfaceTemperatureKelvin);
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
            sample.stratigraphy.valid = false;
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
