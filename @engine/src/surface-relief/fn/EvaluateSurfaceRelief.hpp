// Cohesive unified surface relief sampler (695 lines): owns Delaunay triangle barycentric gathering, single- and
// dual-stage planetary cascade sampling, local surface-flow, magma-ocean crust parity, live bolide crater, and
// live seismic overlay composition.
#pragma once

#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"
#include "surface-relief/fn/EvaluatePlanetaryCascadePoint.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/schema/SingleDelaunayTriangleRegion.hpp"
#include "surface-relief/schema/SurfaceMaterialSample.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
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

struct LocatedPlanetaryDelaunayTriangle {
    core::Vector3Double direction{};
    std::uint32_t nearestCellIndex = 0U;
    std::uint32_t triangleIndex = 0U;
    std::array<std::uint32_t, 3U> vertexCellIndices{};
    std::array<double, 3U> barycentricWeights{};
    std::array<double, 3U> vertexElevations{};
    std::array<double, 3U> vertexDamages{};
    std::array<double, 3U> vertexHorizons{};
    std::array<double, 3U> vertexSlopes{};
    std::array<CellStratigraphySummary, 3U> vertexStratigraphy{};
    float surfaceTemperatureKelvin = 0.0f;
    glm::vec3 fallbackAlbedo = defaultMatteSurfaceAlbedoRgb;
    float mobileFluidDepthMeters = 0.0f;
    float liquidMassFraction = 0.0f;
    float solidusTemperatureKelvin = 0.0f;
    float liquidusTemperatureKelvin = 0.0f;
    float meltPercolationThreshold = 0.40f;
    bool hasNearbyMoltenFluid = false;
};

inline void populateLocatedMoltenSurfaceFields(const PlanetarySurfaceRelief& relief,
                                               const std::array<std::uint32_t, 3U>& vertices,
                                               const std::array<double, 3U>& weights,
                                               LocatedPlanetaryDelaunayTriangle& located) noexcept {
    if (!relief.hasAuthoritativeMoltenSurface) {
        return;
    }
    const std::uint32_t firstVertexIndex = vertices[0U];
    const std::uint32_t secondVertexIndex = vertices[1U];
    const std::uint32_t thirdVertexIndex = vertices[2U];
    const double firstWeight = weights[0U];
    const double secondWeight = weights[1U];
    const double thirdWeight = weights[2U];
    located.mobileFluidDepthMeters =
        static_cast<float>(firstWeight * static_cast<double>(relief.cellMobileFluidDepthMeters[firstVertexIndex]) +
                           secondWeight * static_cast<double>(relief.cellMobileFluidDepthMeters[secondVertexIndex]) +
                           thirdWeight * static_cast<double>(relief.cellMobileFluidDepthMeters[thirdVertexIndex]));
    located.liquidMassFraction = static_cast<float>(
        std::clamp(firstWeight * static_cast<double>(relief.cellLiquidMassFractions[firstVertexIndex]) +
                       secondWeight * static_cast<double>(relief.cellLiquidMassFractions[secondVertexIndex]) +
                       thirdWeight * static_cast<double>(relief.cellLiquidMassFractions[thirdVertexIndex]),
                   0.0, 1.0));
    located.hasNearbyMoltenFluid = relief.cellHasNearbyMoltenFluid[firstVertexIndex] != 0U ||
                                   relief.cellHasNearbyMoltenFluid[secondVertexIndex] != 0U ||
                                   relief.cellHasNearbyMoltenFluid[thirdVertexIndex] != 0U;
    double validWeightSum = 0.0;
    double solidusSum = 0.0;
    double liquidusSum = 0.0;
    double percolationSum = 0.0;
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const std::uint32_t vertex = vertices[corner];
        const double weight = weights[corner];
        const float vertexSolidus = relief.cellSolidusTemperaturesKelvin[vertex];
        const float vertexLiquidus = relief.cellLiquidusTemperaturesKelvin[vertex];
        if (weight > 0.0 && vertexSolidus > 0.0f && vertexLiquidus > vertexSolidus) {
            solidusSum += weight * static_cast<double>(vertexSolidus);
            liquidusSum += weight * static_cast<double>(vertexLiquidus);
            percolationSum += weight * static_cast<double>(relief.cellMeltPercolationThresholds[vertex]);
            validWeightSum += weight;
        }
    }
    if (validWeightSum > 1.0e-6) {
        located.solidusTemperatureKelvin = static_cast<float>(solidusSum / validWeightSum);
        located.liquidusTemperatureKelvin = static_cast<float>(liquidusSum / validWeightSum);
        located.meltPercolationThreshold = static_cast<float>(std::clamp(percolationSum / validWeightSum, 0.05, 0.95));
    }
}

[[nodiscard]] inline LocatedPlanetaryDelaunayTriangle locatePlanetaryDelaunayTriangleWithHint(
    const PlanetarySurfaceRelief& relief, glm::dvec3 surfaceDirection, std::uint32_t& hintTriangleIndex,
    bool elevationOnly = false, const SingleDelaunayTriangleRegion* singleTriangleRegion = nullptr) noexcept {
    LocatedPlanetaryDelaunayTriangle located{};
    located.direction = {surfaceDirection.x, surfaceDirection.y, surfaceDirection.z};
    if (singleTriangleRegion != nullptr && singleTriangleRegion->valid) {
        const double signedVolumeZero =
            core::computeDotProduct(located.direction, singleTriangleRegion->edgeNormalZero);
        const double signedVolumeOne = core::computeDotProduct(located.direction, singleTriangleRegion->edgeNormalOne);
        const double signedVolumeTwo = core::computeDotProduct(located.direction, singleTriangleRegion->edgeNormalTwo);
        if (signedVolumeZero >= -1.0e-13 && signedVolumeOne >= -1.0e-13 && signedVolumeTwo >= -1.0e-13) {
            const double clampedWeightZero = std::max(0.0, signedVolumeOne);
            const double clampedWeightOne = std::max(0.0, signedVolumeTwo);
            const double clampedWeightTwo = std::max(0.0, signedVolumeZero);
            const double weightSum = clampedWeightZero + clampedWeightOne + clampedWeightTwo;
            const double inverseWeightSum = (weightSum > 1.0e-18) ? (1.0 / weightSum) : 1.0;
            const double firstWeight = clampedWeightZero * inverseWeightSum;
            const double secondWeight = clampedWeightOne * inverseWeightSum;
            const double thirdWeight = clampedWeightTwo * inverseWeightSum;
            located.nearestCellIndex = singleTriangleRegion->nearestCellIndex;
            located.triangleIndex = singleTriangleRegion->triangleIndex;
            located.vertexCellIndices = singleTriangleRegion->vertexCellIndices;
            located.barycentricWeights = {firstWeight, secondWeight, thirdWeight};
            located.vertexElevations = singleTriangleRegion->vertexElevations;
            if (!elevationOnly) {
                located.vertexDamages = singleTriangleRegion->vertexDamages;
                located.vertexHorizons = singleTriangleRegion->vertexHorizons;
                located.vertexSlopes = singleTriangleRegion->vertexSlopes;
                located.vertexStratigraphy = singleTriangleRegion->vertexStratigraphy;
                if (singleTriangleRegion->hasMatteAlbedos) {
                    located.fallbackAlbedo =
                        static_cast<float>(firstWeight) * singleTriangleRegion->vertexMatteAlbedoRgb[0U] +
                        static_cast<float>(secondWeight) * singleTriangleRegion->vertexMatteAlbedoRgb[1U] +
                        static_cast<float>(thirdWeight) * singleTriangleRegion->vertexMatteAlbedoRgb[2U];
                }
            }
            if (singleTriangleRegion->hasTemperatures) {
                located.surfaceTemperatureKelvin =
                    static_cast<float>(firstWeight * singleTriangleRegion->vertexTemperaturesKelvin[0U] +
                                       secondWeight * singleTriangleRegion->vertexTemperaturesKelvin[1U] +
                                       thirdWeight * singleTriangleRegion->vertexTemperaturesKelvin[2U]);
            }
            populateLocatedMoltenSurfaceFields(relief, located.vertexCellIndices, located.barycentricWeights, located);
            hintTriangleIndex = singleTriangleRegion->triangleIndex;
            return located;
        }
    }
    const auto location =
        world::voronoiSphere::locateDelaunayBarycentricWithHint(*relief.grid, located.direction, hintTriangleIndex);
    located.nearestCellIndex = location.nearestCellIndex;
    located.triangleIndex = location.triangleIndex;
    located.vertexCellIndices = location.vertexCellIndices;
    located.barycentricWeights = location.barycentricWeights;
    const auto firstVertexIndex = location.vertexCellIndices[0];
    const auto secondVertexIndex = location.vertexCellIndices[1];
    const auto thirdVertexIndex = location.vertexCellIndices[2];
    const double firstWeight = location.barycentricWeights[0];
    const double secondWeight = location.barycentricWeights[1];
    const double thirdWeight = location.barycentricWeights[2];

    located.vertexElevations = {
        relief.cellElevationsMeters[firstVertexIndex],
        relief.cellElevationsMeters[secondVertexIndex],
        relief.cellElevationsMeters[thirdVertexIndex],
    };
    if (!elevationOnly) {
        if (relief.hasPlasticDamage) {
            located.vertexDamages = {
                static_cast<double>(relief.cellPlasticDamages[firstVertexIndex]),
                static_cast<double>(relief.cellPlasticDamages[secondVertexIndex]),
                static_cast<double>(relief.cellPlasticDamages[thirdVertexIndex]),
            };
        }
        located.vertexHorizons = relief.hasStratigraphy
                                     ? std::array<double, 3U>{relief.cellHorizonElevationsMeters[firstVertexIndex],
                                                              relief.cellHorizonElevationsMeters[secondVertexIndex],
                                                              relief.cellHorizonElevationsMeters[thirdVertexIndex]}
                                     : located.vertexElevations;
        if (relief.cellSlopeMagnitudes.size() == relief.cellElevationsMeters.size()) {
            located.vertexSlopes = {
                static_cast<double>(relief.cellSlopeMagnitudes[firstVertexIndex]),
                static_cast<double>(relief.cellSlopeMagnitudes[secondVertexIndex]),
                static_cast<double>(relief.cellSlopeMagnitudes[thirdVertexIndex]),
            };
        }
        if (relief.hasStratigraphy) {
            located.vertexStratigraphy = {
                relief.cellStratigraphy[firstVertexIndex],
                relief.cellStratigraphy[secondVertexIndex],
                relief.cellStratigraphy[thirdVertexIndex],
            };
        }
        if (!relief.cellMatteAlbedoRgb.empty()) {
            located.fallbackAlbedo = static_cast<float>(firstWeight) * relief.cellMatteAlbedoRgb[firstVertexIndex] +
                                     static_cast<float>(secondWeight) * relief.cellMatteAlbedoRgb[secondVertexIndex] +
                                     static_cast<float>(thirdWeight) * relief.cellMatteAlbedoRgb[thirdVertexIndex];
        }
    }
    if (!relief.cellSurfaceTemperaturesKelvin.empty()) {
        located.surfaceTemperatureKelvin = static_cast<float>(
            firstWeight * static_cast<double>(relief.cellSurfaceTemperaturesKelvin[firstVertexIndex]) +
            secondWeight * static_cast<double>(relief.cellSurfaceTemperaturesKelvin[secondVertexIndex]) +
            thirdWeight * static_cast<double>(relief.cellSurfaceTemperaturesKelvin[thirdVertexIndex]));
    }
    populateLocatedMoltenSurfaceFields(relief, located.vertexCellIndices, located.barycentricWeights, located);
    return located;
}

[[nodiscard]] inline SurfaceMaterialSample buildPlanetaryMaterialSample(
    const PlanetarySurfaceRelief& relief, const UnifiedCrustalPointEvaluation& evaluated,
    const LocatedPlanetaryDelaunayTriangle& located) noexcept {
    SurfaceMaterialSample sample{};
    sample.nearestColumnIndex = located.nearestCellIndex;
    sample.triangleIndex = located.triangleIndex;
    sample.column = makeSurfaceVoxelColumn(evaluated.elevationMeters);
    sample.surfaceTemperatureKelvin = evaluated.effectiveTemperatureKelvin;
    sample.matteAlbedoRgb = evaluated.matteAlbedoRgb;
    sample.stratigraphy = evaluated.stratigraphy;
    sample.mobileFluidDepthMeters = std::max(located.mobileFluidDepthMeters, evaluated.mobileFluidDepthMeters);
    sample.liquidMassFraction = located.liquidMassFraction;
    sample.solidusTemperatureKelvin = located.solidusTemperatureKelvin;
    sample.liquidusTemperatureKelvin = located.liquidusTemperatureKelvin;
    sample.meltPercolationThreshold = located.meltPercolationThreshold;
    sample.hasNearbyMoltenFluid = located.hasNearbyMoltenFluid;
    sample.impactCraterOptical = evaluated.impactCraterOptical;
    if (evaluated.hasOverhangGap && evaluated.overhangCeilingElevationMeters > evaluated.overhangFloorElevationMeters) {
        constexpr std::int32_t minimumRoofSlabLayers = 4; // >= 1.0 m solid intact bedrock roof slab
        const std::int32_t floorLayer =
            makeSurfaceVoxelColumn(static_cast<double>(evaluated.overhangFloorElevationMeters)).topLayer;
        const std::int32_t rawCeilingLayer =
            makeSurfaceVoxelColumn(static_cast<double>(evaluated.overhangCeilingElevationMeters)).topLayer;
        const std::int32_t roofTopLayer =
            std::max(sample.column.topLayer,
                     makeSurfaceVoxelColumn(static_cast<double>(evaluated.overhangRoofElevationMeters)).topLayer);
        const std::int32_t clampedCeilingLayer = std::min(rawCeilingLayer, roofTopLayer - minimumRoofSlabLayers);
        if (clampedCeilingLayer > floorLayer) {
            sample.column.topLayer = roofTopLayer;
            sample.column.floorLayer = floorLayer;
            sample.column.ceilingLayer = clampedCeilingLayer;
        }
    } else if (relief.hasSurfaceGaps) {
        const auto& nearestColumn = relief.cellColumns[located.nearestCellIndex];
        if (hasSurfaceGap(nearestColumn) && nearestColumn.ceilingLayer < sample.column.topLayer) {
            sample.column.floorLayer = nearestColumn.floorLayer;
            sample.column.ceilingLayer = nearestColumn.ceilingLayer;
        }
    }
    return sample;
}

[[nodiscard]] inline SurfaceMaterialSample buildPlanetaryMaterialSample(const PlanetarySurfaceRelief& relief,
                                                                        const UnifiedCrustalPointEvaluation& evaluated,
                                                                        std::uint32_t nearestCellIndex,
                                                                        std::uint32_t triangleIndex) noexcept {
    LocatedPlanetaryDelaunayTriangle located{};
    located.nearestCellIndex = nearestCellIndex;
    located.triangleIndex = triangleIndex;
    return buildPlanetaryMaterialSample(relief, evaluated, located);
}

struct DualStageSurfaceMaterialSample {
    SurfaceMaterialSample primary{};
    SurfaceMaterialSample secondary{};
    double primaryElevationMeters = 0.0;
    double secondaryElevationMeters = 0.0;
    bool hasDistinctSecondary = false;
};

// Samples unified authoritative surface elevation, radiating skin temperature, two-stage regional continuum cascade
// (65.5 km @ 256 m Stage A -> 4.1 km @ 16 m Stage B), physical impact craters, and 4-layer optical stratigraphy.
[[nodiscard]] inline SurfaceMaterialSample samplePlanetarySurfaceWithHint(
    const PlanetarySurfaceRelief& relief, glm::dvec3 surfaceDirection, std::uint32_t& hintTriangleIndex,
    double* continuousElevationOut = nullptr,
    const regionalCrustCascade::RegionalCascadeSamplingOptions* cascadeOptions = nullptr,
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters = nullptr,
    bool elevationOnly = false, const SingleDelaunayTriangleRegion* singleTriangleRegion = nullptr,
    double filterWidthMeters = 0.25) noexcept {
    SurfaceMaterialSample sample{};
    if (!hasValidPlanetarySurfaceRelief(relief)) {
        if (continuousElevationOut != nullptr) {
            *continuousElevationOut = 0.0;
        }
        return sample;
    }
    const auto located = locatePlanetaryDelaunayTriangleWithHint(relief, surfaceDirection, hintTriangleIndex,
                                                                 elevationOnly, singleTriangleRegion);
    if (!relief.interpolateDelaunay) {
        const std::size_t cellIndex = located.nearestCellIndex;
        sample.nearestColumnIndex = located.nearestCellIndex;
        sample.triangleIndex = located.triangleIndex;
        sample.column = relief.cellColumns[cellIndex];
        sample.surfaceTemperatureKelvin = readPlanetaryCellTemperatureKelvin(relief, cellIndex);
        sample.matteAlbedoRgb = readPlanetaryCellMatteAlbedoRgb(relief, cellIndex);
        if (relief.hasAuthoritativeMoltenSurface) {
            sample.mobileFluidDepthMeters = relief.cellMobileFluidDepthMeters[cellIndex];
            sample.liquidMassFraction = relief.cellLiquidMassFractions[cellIndex];
            sample.solidusTemperatureKelvin = relief.cellSolidusTemperaturesKelvin[cellIndex];
            sample.liquidusTemperatureKelvin = relief.cellLiquidusTemperaturesKelvin[cellIndex];
            sample.meltPercolationThreshold = relief.cellMeltPercolationThresholds[cellIndex];
            sample.hasNearbyMoltenFluid = relief.cellHasNearbyMoltenFluid[cellIndex] != 0U;
        }
        if (continuousElevationOut != nullptr) {
            *continuousElevationOut = relief.cellElevationsMeters[cellIndex];
        }
        return sample;
    }
    const auto evaluated = evaluatePlanetarySurfacePointWithCascade(
        relief, located.direction, located.nearestCellIndex, located.vertexElevations, located.vertexDamages,
        located.vertexHorizons, located.vertexSlopes, located.vertexStratigraphy, located.barycentricWeights,
        located.surfaceTemperatureKelvin, located.fallbackAlbedo, cascadeOptions, regionalImpactCraters,
        &located.vertexCellIndices, elevationOnly, filterWidthMeters);
    if (continuousElevationOut != nullptr) {
        *continuousElevationOut = evaluated.elevationMeters;
    }
    return buildPlanetaryMaterialSample(relief, evaluated, located);
}

[[nodiscard]] inline DualStageSurfaceMaterialSample samplePlanetarySurfaceDualStageWithHint(
    const PlanetarySurfaceRelief& relief, glm::dvec3 surfaceDirection, std::uint32_t& hintTriangleIndex,
    PlanetaryCascadeEvaluationMode evaluationMode, bool cacheOnlyNonBlocking,
    PlanetaryCascadeTileFootprint* footprint = nullptr,
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters = nullptr,
    bool elevationOnly = false, const SingleDelaunayTriangleRegion* singleTriangleRegion = nullptr,
    double filterWidthMeters = 0.25) {
    DualStageSurfaceMaterialSample output{};
    if (!hasValidPlanetarySurfaceRelief(relief)) {
        return output;
    }
    const auto located = locatePlanetaryDelaunayTriangleWithHint(relief, surfaceDirection, hintTriangleIndex,
                                                                 elevationOnly, singleTriangleRegion);
    if (!relief.interpolateDelaunay) {
        const std::size_t cellIndex = located.nearestCellIndex;
        output.primary.nearestColumnIndex = located.nearestCellIndex;
        output.primary.triangleIndex = located.triangleIndex;
        output.primary.column = relief.cellColumns[cellIndex];
        output.primary.surfaceTemperatureKelvin = readPlanetaryCellTemperatureKelvin(relief, cellIndex);
        output.primary.matteAlbedoRgb = readPlanetaryCellMatteAlbedoRgb(relief, cellIndex);
        if (relief.hasAuthoritativeMoltenSurface) {
            output.primary.mobileFluidDepthMeters = relief.cellMobileFluidDepthMeters[cellIndex];
            output.primary.liquidMassFraction = relief.cellLiquidMassFractions[cellIndex];
            output.primary.solidusTemperatureKelvin = relief.cellSolidusTemperaturesKelvin[cellIndex];
            output.primary.liquidusTemperatureKelvin = relief.cellLiquidusTemperaturesKelvin[cellIndex];
            output.primary.meltPercolationThreshold = relief.cellMeltPercolationThresholds[cellIndex];
            output.primary.hasNearbyMoltenFluid = relief.cellHasNearbyMoltenFluid[cellIndex] != 0U;
        }
        output.primaryElevationMeters = relief.cellElevationsMeters[cellIndex];
        output.secondary = output.primary;
        output.secondaryElevationMeters = output.primaryElevationMeters;
        return output;
    }
    const auto evaluated = evaluatePlanetarySurfaceDualStagePoint(
        relief, located.direction, located.nearestCellIndex, located.vertexElevations, located.vertexDamages,
        located.vertexHorizons, located.vertexSlopes, located.vertexStratigraphy, located.barycentricWeights,
        located.surfaceTemperatureKelvin, located.fallbackAlbedo, evaluationMode, cacheOnlyNonBlocking, footprint,
        regionalImpactCraters, &located.vertexCellIndices, elevationOnly, filterWidthMeters);
    output.primaryElevationMeters = evaluated.primary.elevationMeters;
    output.secondaryElevationMeters = evaluated.secondary.elevationMeters;
    output.primary = buildPlanetaryMaterialSample(relief, evaluated.primary, located);
    output.secondary = evaluated.hasDistinctSecondary
                           ? buildPlanetaryMaterialSample(relief, evaluated.secondary, located)
                           : output.primary;
    output.hasDistinctSecondary = evaluated.hasDistinctSecondary;
    return output;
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
    return samplePlanetarySurfaceWithHint(relief, surfaceDirection, hint, nullptr, nullptr, nullptr, true).column;
}

[[nodiscard]] inline double readPlanetarySurfaceElevationMeters(const PlanetarySurfaceRelief& relief,
                                                                glm::dvec3 surfaceDirection) noexcept {
    return surfaceVoxelColumnElevationMeters(readPlanetarySurfaceVoxelColumn(relief, surfaceDirection));
}

[[nodiscard]] inline double resolvePlanetarySampleMoltenBulkTemperatureKelvin(
    const SurfaceMaterialSample& sample, const LocalSurfaceFlowSnapshot* localFlow,
    double surfaceTemperatureOverrideKelvin = -1.0, double fallbackSolidusKelvin = defaultMagmaCrustSolidusKelvin,
    double fallbackLiquidusKelvin = defaultMagmaCrustLiquidusKelvin, double fallbackPercolation = 0.40) noexcept {
    const double effectiveSurfaceTemperatureKelvin = surfaceTemperatureOverrideKelvin >= 0.0
                                                         ? surfaceTemperatureOverrideKelvin
                                                         : static_cast<double>(sample.surfaceTemperatureKelvin);
    const bool hasSampleMeltingWindow =
        sample.solidusTemperatureKelvin > 0.0f && sample.liquidusTemperatureKelvin > sample.solidusTemperatureKelvin;
    const bool hasFlowMeltingWindow = localFlow != nullptr && localFlow->ambientSkinSolidusKelvin > 0.0 &&
                                      localFlow->ambientSkinLiquidusKelvin > localFlow->ambientSkinSolidusKelvin;
    const double resolvedSolidusKelvin =
        hasSampleMeltingWindow ? static_cast<double>(sample.solidusTemperatureKelvin)
                               : (hasFlowMeltingWindow ? localFlow->ambientSkinSolidusKelvin : fallbackSolidusKelvin);
    const double resolvedLiquidusKelvin =
        hasSampleMeltingWindow ? static_cast<double>(sample.liquidusTemperatureKelvin)
                               : (hasFlowMeltingWindow ? localFlow->ambientSkinLiquidusKelvin : fallbackLiquidusKelvin);
    const double resolvedPercolation =
        (sample.meltPercolationThreshold > 0.0f && sample.meltPercolationThreshold < 1.0f)
            ? static_cast<double>(sample.meltPercolationThreshold)
            : ((localFlow != nullptr && localFlow->ambientSkinPercolationThreshold > 0.0 &&
                localFlow->ambientSkinPercolationThreshold < 1.0)
                   ? localFlow->ambientSkinPercolationThreshold
                   : fallbackPercolation);
    return resolveAuthoritativeMoltenBulkTemperatureKelvin(
        effectiveSurfaceTemperatureKelvin, resolvedSolidusKelvin, resolvedLiquidusKelvin,
        static_cast<double>(sample.mobileFluidDepthMeters), static_cast<double>(sample.liquidMassFraction),
        resolvedPercolation);
}

// Shared molten-crust fallback when localFlow is absent, ensuring single-stage and dual-stage samplers agree on
// elevation, surface temperature, matte albedo, stratigraphy invalidation, and crater overlay blending.
inline void applyFallbackPlanetaryMagmaOceanCrust(const PlanetarySurfaceRelief& planetary, glm::dvec3 surfaceDirection,
                                                  bool usePhotometricAreaAverage, SurfaceMaterialSample& sample,
                                                  double& elevationMetersInOut) noexcept {
    if (!planetary.hasAuthoritativeMoltenSurface) {
        return;
    }
    const double resolvedSolidusKelvin = sample.solidusTemperatureKelvin > 0.0f
                                             ? static_cast<double>(sample.solidusTemperatureKelvin)
                                             : defaultMagmaCrustSolidusKelvin;
    const double resolvedLiquidusKelvin = sample.liquidusTemperatureKelvin > sample.solidusTemperatureKelvin
                                              ? static_cast<double>(sample.liquidusTemperatureKelvin)
                                              : defaultMagmaCrustLiquidusKelvin;
    const double resolvedPercolation =
        (sample.meltPercolationThreshold > 0.0f && sample.meltPercolationThreshold < 1.0f)
            ? static_cast<double>(sample.meltPercolationThreshold)
            : 0.40;
    const double resolvedBulkTemperatureKelvin = resolveAuthoritativeMoltenBulkTemperatureKelvin(
        static_cast<double>(sample.surfaceTemperatureKelvin), resolvedSolidusKelvin, resolvedLiquidusKelvin,
        static_cast<double>(sample.mobileFluidDepthMeters), static_cast<double>(sample.liquidMassFraction),
        resolvedPercolation);
    if (!canEvaluateMagmaOceanCrust(resolvedBulkTemperatureKelvin, resolvedSolidusKelvin, resolvedLiquidusKelvin,
                                    static_cast<double>(sample.mobileFluidDepthMeters), sample.hasNearbyMoltenFluid)) {
        return;
    }
    const std::uint64_t planetarySeed = derivePlanetaryBasaltCrustSeed(planetary.planetSeed);
    const MagmaOceanCrustSample crust = evaluateMagmaOceanCrust(
        MagmaOceanCrustQuery{
            .surfaceDirectionUnit = surfaceDirection,
            .planetRadiusMeters = planetary.referenceRadiusMeters,
            .bulkTemperatureKelvin = resolvedBulkTemperatureKelvin,
            .solidusTemperatureKelvin = resolvedSolidusKelvin,
            .liquidusTemperatureKelvin = resolvedLiquidusKelvin,
            .mobileDepthMeters = static_cast<double>(sample.mobileFluidDepthMeters),
            .liquidMassFraction = static_cast<double>(sample.liquidMassFraction),
            .meltPercolationThreshold = resolvedPercolation,
            .elapsedSeconds = 0.0,
            .filterWidthMeters = 0.25,
            .worldCrustSeed = planetarySeed,
            .hasNearbyMoltenFluid = sample.hasNearbyMoltenFluid,
            .photometricAreaAverageOnly = usePhotometricAreaAverage,
        },
        sample.matteAlbedoRgb);
    if (crust.crustActivityWeight > 1.0e-5f) {
        elevationMetersInOut += crust.elevationDeltaMeters;
        sample.column = makeSurfaceVoxelColumn(elevationMetersInOut);
        sample.surfaceTemperatureKelvin = crust.surfaceTemperatureKelvin;
        sample.matteAlbedoRgb = crust.matteAlbedoRgb;
        sample.stratigraphy.valid = false;
        if (sample.impactCraterOptical.active) {
            sample.impactCraterOptical.overlayBlendWeight = std::clamp(crust.crustActivityWeight, 0.0f, 1.0f);
            sample.impactCraterOptical.overlayAlbedoRgb = crust.matteAlbedoRgb;
        }
    }
}

[[nodiscard]] inline SurfaceMaterialSample sampleSurfaceReliefWithHint(
    const SurfaceRelief& relief, glm::dvec3 surfaceDirection, std::uint32_t& hintTriangleIndex,
    double* continuousElevationOut = nullptr,
    const regionalCrustCascade::RegionalCascadeSamplingOptions* cascadeOptions = nullptr,
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters = nullptr,
    bool elevationOnly = false, const SingleDelaunayTriangleRegion* singleTriangleRegion = nullptr) noexcept {
    double elevationMeters = surfaceVoxelColumnElevationMeters(relief.reference);
    SurfaceMaterialSample sample{
        .column = relief.reference,
        .surfaceTemperatureKelvin = 0.0f,
        .matteAlbedoRgb = defaultMatteSurfaceAlbedoRgb,
    };
    if (relief.planetaryCells && hasValidPlanetarySurfaceRelief(*relief.planetaryCells)) {
        sample = samplePlanetarySurfaceWithHint(*relief.planetaryCells, surfaceDirection, hintTriangleIndex,
                                                &elevationMeters, cascadeOptions, regionalImpactCraters, elevationOnly,
                                                singleTriangleRegion);
    }
    if (relief.localFlow && hasValidLocalSurfaceFlowSnapshot(*relief.localFlow)) {
        const bool usePhotometricAreaAverage =
            cascadeOptions != nullptr && cascadeOptions->allowNonBlockingVisualFallback;
        const float rawPlanetaryTemperatureKelvin = sample.surfaceTemperatureKelvin;
        sample.surfaceTemperatureKelvin =
            evaluateAmbientQuiescentSkinTemperatureKelvin(*relief.localFlow, rawPlanetaryTemperatureKelvin);
        double blendedElevation = elevationMeters;
        float blendedTemperature = sample.surfaceTemperatureKelvin;
        glm::vec3 blendedAlbedo = sample.matteAlbedoRgb;
        double flowBlendWeight = 0.0;
        glm::vec3 flowPatchAlbedo{0.0f};
        float crustActivityWeight = 0.0f;
        if (sampleLocalSurfaceFlowOverlay(*relief.localFlow, surfaceDirection, elevationMeters,
                                          sample.surfaceTemperatureKelvin, sample.matteAlbedoRgb, blendedElevation,
                                          blendedTemperature, blendedAlbedo, 0.25, usePhotometricAreaAverage,
                                          &flowBlendWeight, &flowPatchAlbedo)) {
            elevationMeters = blendedElevation;
            sample.column = makeSurfaceVoxelColumn(elevationMeters);
            sample.surfaceTemperatureKelvin = blendedTemperature;
            sample.matteAlbedoRgb = blendedAlbedo;
            sample.stratigraphy.valid = false;
            if (sample.impactCraterOptical.active) {
                sample.impactCraterOptical.overlayBlendWeight =
                    std::clamp(static_cast<float>(flowBlendWeight), 0.0f, 1.0f);
                sample.impactCraterOptical.overlayAlbedoRgb = flowPatchAlbedo;
            }
        } else if (applyMagmaOceanCrustToFlowOverlay(
                       *relief.localFlow, surfaceDirection, 0.25,
                       resolvePlanetarySampleMoltenBulkTemperatureKelvin(
                           sample, relief.localFlow.get(), static_cast<double>(rawPlanetaryTemperatureKelvin)),
                       static_cast<double>(sample.mobileFluidDepthMeters),
                       static_cast<double>(sample.liquidMassFraction), elevationMeters, blendedTemperature,
                       blendedAlbedo, sample.hasNearbyMoltenFluid, usePhotometricAreaAverage,
                       static_cast<double>(sample.solidusTemperatureKelvin),
                       static_cast<double>(sample.liquidusTemperatureKelvin),
                       static_cast<double>(sample.meltPercolationThreshold), &crustActivityWeight)) {
            sample.column = makeSurfaceVoxelColumn(elevationMeters);
            sample.surfaceTemperatureKelvin = blendedTemperature;
            sample.matteAlbedoRgb = blendedAlbedo;
            sample.stratigraphy.valid = false;
            if (sample.impactCraterOptical.active) {
                sample.impactCraterOptical.overlayBlendWeight = std::clamp(crustActivityWeight, 0.0f, 1.0f);
                sample.impactCraterOptical.overlayAlbedoRgb = blendedAlbedo;
            }
        }
    } else if (relief.planetaryCells && relief.planetaryCells->hasAuthoritativeMoltenSurface) {
        const bool usePhotometricAreaAverage =
            cascadeOptions != nullptr && cascadeOptions->allowNonBlockingVisualFallback;
        applyFallbackPlanetaryMagmaOceanCrust(*relief.planetaryCells, surfaceDirection, usePhotometricAreaAverage,
                                              sample, elevationMeters);
    }
    if (relief.liveBolideCraters && surfaceBolides::hasActiveLiveBolideCraters(relief.liveBolideCraters.get())) {
        if (surfaceBolides::applyLiveBolideCraterLedgerOverlay(
                *relief.liveBolideCraters, surfaceDirection, elevationMeters, sample.surfaceTemperatureKelvin,
                sample.matteAlbedoRgb, true, &sample.impactCraterOptical)) {
            sample.column = makeSurfaceVoxelColumn(elevationMeters);
            sample.stratigraphy.valid = false;
        }
    }
    if (relief.liveSeismicEdits && seismicMechanics::hasActiveLiveSeismicEdits(relief.liveSeismicEdits.get())) {
        if (seismicMechanics::applyLiveSeismicLedgerOverlay(*relief.liveSeismicEdits, surfaceDirection, elevationMeters,
                                                            sample.surfaceTemperatureKelvin, sample.matteAlbedoRgb)) {
            sample.column = makeSurfaceVoxelColumn(elevationMeters);
            sample.stratigraphy.valid = false;
        }
    }
    if (continuousElevationOut != nullptr) {
        *continuousElevationOut = elevationMeters;
    }
    return sample;
}

[[nodiscard]] inline DualStageSurfaceMaterialSample sampleSurfaceReliefDualStageWithHint(
    const SurfaceRelief& relief, glm::dvec3 surfaceDirection, std::uint32_t& hintTriangleIndex,
    PlanetaryCascadeEvaluationMode evaluationMode, bool cacheOnlyNonBlocking,
    PlanetaryCascadeTileFootprint* footprint = nullptr, bool includeDepositedBolideVoxels = true,
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters = nullptr,
    bool elevationOnly = false) {
    DualStageSurfaceMaterialSample result{};
    if (relief.planetaryCells && hasValidPlanetarySurfaceRelief(*relief.planetaryCells)) {
        result = samplePlanetarySurfaceDualStageWithHint(*relief.planetaryCells, surfaceDirection, hintTriangleIndex,
                                                         evaluationMode, cacheOnlyNonBlocking, footprint,
                                                         regionalImpactCraters, elevationOnly);
    } else {
        result.primary.column = relief.reference;
        result.primary.matteAlbedoRgb = defaultMatteSurfaceAlbedoRgb;
        result.primaryElevationMeters = surfaceVoxelColumnElevationMeters(relief.reference);
        result.secondary = result.primary;
        result.secondaryElevationMeters = result.primaryElevationMeters;
    }
    const bool hasFlow = relief.localFlow && hasValidLocalSurfaceFlowSnapshot(*relief.localFlow);
    const bool hasFallbackMoltenCrust =
        !hasFlow && relief.planetaryCells && relief.planetaryCells->hasAuthoritativeMoltenSurface;
    const bool hasLiveBolideCraters =
        relief.liveBolideCraters && surfaceBolides::hasActiveLiveBolideCraters(relief.liveBolideCraters.get());
    const bool hasLiveSeismicEdits =
        relief.liveSeismicEdits && seismicMechanics::hasActiveLiveSeismicEdits(relief.liveSeismicEdits.get());
    if (hasFlow || hasFallbackMoltenCrust || hasLiveBolideCraters || hasLiveSeismicEdits) {
        const auto applyOverlays = [&](SurfaceMaterialSample& stageSample, double& stageElevationMeters) noexcept {
            if (hasFlow) {
                const float rawPlanetaryTemperatureKelvin = stageSample.surfaceTemperatureKelvin;
                stageSample.surfaceTemperatureKelvin =
                    evaluateAmbientQuiescentSkinTemperatureKelvin(*relief.localFlow, rawPlanetaryTemperatureKelvin);
                double blendedElevation = stageElevationMeters;
                float blendedTemperature = stageSample.surfaceTemperatureKelvin;
                glm::vec3 blendedAlbedo = stageSample.matteAlbedoRgb;
                double flowBlendWeight = 0.0;
                glm::vec3 flowPatchAlbedo{0.0f};
                float crustActivityWeight = 0.0f;
                if (sampleLocalSurfaceFlowOverlay(*relief.localFlow, surfaceDirection, stageElevationMeters,
                                                  stageSample.surfaceTemperatureKelvin, stageSample.matteAlbedoRgb,
                                                  blendedElevation, blendedTemperature, blendedAlbedo, 0.25, false,
                                                  &flowBlendWeight, &flowPatchAlbedo)) {
                    stageElevationMeters = blendedElevation;
                    stageSample.column = makeSurfaceVoxelColumn(blendedElevation);
                    stageSample.surfaceTemperatureKelvin = blendedTemperature;
                    stageSample.matteAlbedoRgb = blendedAlbedo;
                    stageSample.stratigraphy.valid = false;
                    if (stageSample.impactCraterOptical.active) {
                        stageSample.impactCraterOptical.overlayBlendWeight =
                            std::clamp(static_cast<float>(flowBlendWeight), 0.0f, 1.0f);
                        stageSample.impactCraterOptical.overlayAlbedoRgb = flowPatchAlbedo;
                    }
                } else if (applyMagmaOceanCrustToFlowOverlay(
                               *relief.localFlow, surfaceDirection, 0.25,
                               resolvePlanetarySampleMoltenBulkTemperatureKelvin(
                                   stageSample, relief.localFlow.get(),
                                   static_cast<double>(rawPlanetaryTemperatureKelvin)),
                               static_cast<double>(stageSample.mobileFluidDepthMeters),
                               static_cast<double>(stageSample.liquidMassFraction), stageElevationMeters,
                               blendedTemperature, blendedAlbedo, stageSample.hasNearbyMoltenFluid, false,
                               static_cast<double>(stageSample.solidusTemperatureKelvin),
                               static_cast<double>(stageSample.liquidusTemperatureKelvin),
                               static_cast<double>(stageSample.meltPercolationThreshold), &crustActivityWeight)) {
                    stageSample.column = makeSurfaceVoxelColumn(stageElevationMeters);
                    stageSample.surfaceTemperatureKelvin = blendedTemperature;
                    stageSample.matteAlbedoRgb = blendedAlbedo;
                    stageSample.stratigraphy.valid = false;
                    if (stageSample.impactCraterOptical.active) {
                        stageSample.impactCraterOptical.overlayBlendWeight =
                            std::clamp(crustActivityWeight, 0.0f, 1.0f);
                        stageSample.impactCraterOptical.overlayAlbedoRgb = blendedAlbedo;
                    }
                }
            } else if (hasFallbackMoltenCrust) {
                applyFallbackPlanetaryMagmaOceanCrust(*relief.planetaryCells, surfaceDirection, false, stageSample,
                                                      stageElevationMeters);
            }
            if (hasLiveBolideCraters && surfaceBolides::applyLiveBolideCraterLedgerOverlay(
                                            *relief.liveBolideCraters, surfaceDirection, stageElevationMeters,
                                            stageSample.surfaceTemperatureKelvin, stageSample.matteAlbedoRgb,
                                            includeDepositedBolideVoxels, &stageSample.impactCraterOptical)) {
                stageSample.column = makeSurfaceVoxelColumn(stageElevationMeters);
                stageSample.stratigraphy.valid = false;
            }
            if (hasLiveSeismicEdits &&
                seismicMechanics::applyLiveSeismicLedgerOverlay(
                    *relief.liveSeismicEdits, surfaceDirection, stageElevationMeters,
                    stageSample.surfaceTemperatureKelvin, stageSample.matteAlbedoRgb, includeDepositedBolideVoxels)) {
                stageSample.column = makeSurfaceVoxelColumn(stageElevationMeters);
                stageSample.stratigraphy.valid = false;
            }
        };
        applyOverlays(result.primary, result.primaryElevationMeters);
        if (result.hasDistinctSecondary) {
            applyOverlays(result.secondary, result.secondaryElevationMeters);
        } else {
            result.secondary = result.primary;
            result.secondaryElevationMeters = result.primaryElevationMeters;
        }
    }
    return result;
}

[[nodiscard]] inline SurfaceVoxelColumn sampleSurfaceVoxelColumn(const SurfaceRelief& relief,
                                                                 glm::dvec3 surfaceDirection) noexcept {
    if ((relief.localFlow && hasValidLocalSurfaceFlowSnapshot(*relief.localFlow)) ||
        (relief.planetaryCells && relief.planetaryCells->hasAuthoritativeMoltenSurface) ||
        (relief.liveBolideCraters && surfaceBolides::hasActiveLiveBolideCraters(relief.liveBolideCraters.get())) ||
        (relief.liveSeismicEdits && seismicMechanics::hasActiveLiveSeismicEdits(relief.liveSeismicEdits.get()))) {
        std::uint32_t hint = invalidDelaunayTriangleHint;
        return sampleSurfaceReliefWithHint(relief, surfaceDirection, hint, nullptr, nullptr, nullptr, true).column;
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
