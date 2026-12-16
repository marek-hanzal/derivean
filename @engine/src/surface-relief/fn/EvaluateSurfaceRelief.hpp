#pragma once

#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateCrustalStratigraphyOptical.hpp"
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

// Samples unified authoritative Voronoi/Delaunay surface elevation, radiating skin temperature, and 4-layer
// 6-rock optical matte diffuse stratigraphy with continuous damage-driven escarpment steepening.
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

    double interpolatedDamage = 0.0;
    const double elevationMeters =
        relief.hasPlasticDamage
            ? evaluateContinuousEscarpmentElevation(vertexElevations, vertexDamages, location.barycentricWeights,
                                                    relief.characteristicCellSpacingMeters, &interpolatedDamage)
            : (firstWeight * vertexElevations[0] + secondWeight * vertexElevations[1] +
               thirdWeight * vertexElevations[2]);

    float surfaceTemperatureKelvin = 0.0f;
    if (!relief.cellSurfaceTemperaturesKelvin.empty()) {
        surfaceTemperatureKelvin = static_cast<float>(
            firstWeight * static_cast<double>(relief.cellSurfaceTemperaturesKelvin[firstVertexIndex]) +
            secondWeight * static_cast<double>(relief.cellSurfaceTemperaturesKelvin[secondVertexIndex]) +
            thirdWeight * static_cast<double>(relief.cellSurfaceTemperaturesKelvin[thirdVertexIndex]));
    }

    glm::vec3 matteAlbedoRgb = defaultMatteSurfaceAlbedoRgb;
    if (relief.hasStratigraphy) {
        const double horizonElevationMeters = firstWeight * relief.cellHorizonElevationsMeters[firstVertexIndex] +
                                              secondWeight * relief.cellHorizonElevationsMeters[secondVertexIndex] +
                                              thirdWeight * relief.cellHorizonElevationsMeters[thirdVertexIndex];
        const auto& firstStrata = relief.cellStratigraphy[firstVertexIndex];
        const auto& secondStrata = relief.cellStratigraphy[secondVertexIndex];
        const auto& thirdStrata = relief.cellStratigraphy[thirdVertexIndex];
        const float firstWeightFloat = static_cast<float>(firstWeight);
        const float secondWeightFloat = static_cast<float>(secondWeight);
        const float thirdWeightFloat = static_cast<float>(thirdWeight);

        std::array<float, 3U> thicknesses{};
        for (std::size_t layerSlot = 0U; layerSlot < 3U; ++layerSlot) {
            thicknesses[layerSlot] = firstWeightFloat * firstStrata.upperLayerThicknessesMeters[layerSlot] +
                                     secondWeightFloat * secondStrata.upperLayerThicknessesMeters[layerSlot] +
                                     thirdWeightFloat * thirdStrata.upperLayerThicknessesMeters[layerSlot];
        }
        std::array<glm::vec3, surfaceStratigraphyLayerCount> modulatedBands{};
        const float damageFloat = static_cast<float>(interpolatedDamage);
        for (std::size_t bandSlot = 0U; bandSlot < surfaceStratigraphyLayerCount; ++bandSlot) {
            const glm::vec3 mineralAlbedo = firstWeightFloat * firstStrata.layerMatteAlbedosRgb[bandSlot] +
                                            secondWeightFloat * secondStrata.layerMatteAlbedosRgb[bandSlot] +
                                            thirdWeightFloat * thirdStrata.layerMatteAlbedosRgb[bandSlot];
            modulatedBands[bandSlot] =
                modulateStratumMatteAlbedoRgb(mineralAlbedo, damageFloat, surfaceTemperatureKelvin);
        }

        const double exhumationDepthMeters = std::max(0.0, horizonElevationMeters - elevationMeters);
        matteAlbedoRgb =
            evaluateStratigraphicAlbedoAtExhumationDepth(thicknesses, modulatedBands, exhumationDepthMeters);

        const float horizonFloat = static_cast<float>(horizonElevationMeters);
        const float capContact = horizonFloat - thicknesses[0];
        const float upperContact = capContact - thicknesses[1];
        const float lowerContact = upperContact - thicknesses[2];
        sample.stratigraphy = StratigraphicColumnSample{
            .horizonElevationMeters = horizonFloat,
            .contactElevationsMeters = {capContact, upperContact, lowerContact},
            .bandMatteAlbedosRgb = modulatedBands,
            .valid = true,
        };
    } else if (!relief.cellMatteAlbedoRgb.empty()) {
        matteAlbedoRgb = static_cast<float>(firstWeight) * relief.cellMatteAlbedoRgb[firstVertexIndex] +
                         static_cast<float>(secondWeight) * relief.cellMatteAlbedoRgb[secondVertexIndex] +
                         static_cast<float>(thirdWeight) * relief.cellMatteAlbedoRgb[thirdVertexIndex];
    }

    if (continuousElevationOut != nullptr) {
        *continuousElevationOut = elevationMeters;
    }
    sample.column = makeSurfaceVoxelColumn(elevationMeters);
    sample.surfaceTemperatureKelvin = surfaceTemperatureKelvin;
    sample.matteAlbedoRgb = matteAlbedoRgb;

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
