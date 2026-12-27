#include "globe-tiles/fn/BakeGlobeTile.hpp"

#include "globe-tiles/constant/GlobeTileSettings.hpp"
#include "globe-tiles/fn/BakeGlobeTileCraters.hpp"
#include "globe-tiles/fn/EncodeBakedGlobeTile.hpp"
#include "globe-tiles/fn/GlobeCubeProjection.hpp"
#include "surface-relief/fn/EvaluateGeologicalSurfaceOptics.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"
#include "surface-relief/fn/EvaluateMultiscaleLandformRelief.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "surface-relief/fn/InterpolateSurfaceProcessFields.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <vector>

namespace derivean::render::world {
namespace {

constexpr std::uint32_t bakeStripCount = 8U;
constexpr std::uint32_t bakeRowsPerStrip = globeTileTotalTexelsPerSide / bakeStripCount;

[[nodiscard]] double smoothUnitStep(double lowerEdge, double upperEdge, double value) noexcept {
    const double span = upperEdge - lowerEdge;
    if (std::abs(span) <= 1.0e-12) {
        return value >= upperEdge ? 1.0 : 0.0;
    }
    const double fraction = std::clamp((value - lowerEdge) / span, 0.0, 1.0);
    return fraction * fraction * (3.0 - 2.0 * fraction);
}

[[nodiscard]] UnpackedGlobeTexelSample evaluateGlobeTileTexel(
    const engine::surfaceExplorer::AuthoritativeCrustalReliefData& authoritativeRelief,
    const derivean::world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const glm::dvec3& unitDirection,
    double safeRadiusMeters, double texelSpacingMeters, double resolvedFloeWeight, bool hasCraters,
    const simulation::crustalImpacts::RegionalImpactCraterSet* activeRegionalCraters, std::uint32_t endBandIndex,
    bool includeGardenedRegolith, std::uint32_t& hintTriangleIndex, std::uint32_t& cachedProcessTriangleIndex,
    std::array<engine::surfaceExplorer::SurfaceProcessPointSample, 3U>& cachedProcessCorners) noexcept {
    const auto& relief = authoritativeRelief.relief;
    const core::Vector3Double directionCore{unitDirection.x, unitDirection.y, unitDirection.z};
    const auto location = derivean::world::voronoiSphere::locateDelaunayBarycentricWithHint(surfaceGrid, directionCore,
                                                                                            hintTriangleIndex);

    double elevationMeters = 0.0;
    double skinTemperatureKelvin = 0.0;
    glm::vec3 matteAlbedoRgb{0.0f};
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const std::uint32_t cellIndex = location.vertexCellIndices[corner];
        const double weight = location.barycentricWeights[corner];
        elevationMeters += weight * relief.cellElevationsMeters[cellIndex];
        skinTemperatureKelvin += weight * static_cast<double>(relief.cellSurfaceTemperaturesKelvin[cellIndex]);
        matteAlbedoRgb += static_cast<float>(weight) * relief.cellMatteAlbedoRgb[cellIndex];
    }

    const double macroBaseElevationMeters = elevationMeters;
    engine::surfaceExplorer::SurfaceProcessPointSample resolvedProcessSample{};
    bool hasResolvedProcessSample = false;
    engine::surfaceExplorer::MultiscaleLandformEvaluation landformEvaluation{};
    engine::surfaceExplorer::SurfaceOpticalProperties sampledOpticalProperties{};
    if (relief.processFields.valid) {
        if (location.triangleIndex != cachedProcessTriangleIndex) {
            for (std::size_t corner = 0U; corner < 3U; ++corner) {
                cachedProcessCorners[corner] = engine::surfaceExplorer::gatherSurfaceProcessCornerSample(
                    relief.processFields, relief.cellPlasticDamages, location.vertexCellIndices[corner]);
            }
            cachedProcessTriangleIndex = location.triangleIndex;
        }
        landformEvaluation = engine::surfaceExplorer::applyMultiscaleLandformRelief(
            engine::surfaceExplorer::MultiscaleLandformReliefInputs{
                .processFields = &relief.processFields,
                .cellPlasticDamages = relief.cellPlasticDamages,
                .cellLiquidMassFractions = relief.cellLiquidMassFractions,
                .hydrosphere = &relief.hydrosphere,
                .hasAuthoritativeSurfaceWater = relief.hasAuthoritativeSurfaceWater,
                .vertexCellIndices = location.vertexCellIndices,
                .barycentricWeights = location.barycentricWeights,
                .surfaceDirectionUnit = unitDirection,
                .planetRadiusMeters = safeRadiusMeters,
                .planetSeed = relief.planetSeed,
                .surfaceTemperatureKelvin = skinTemperatureKelvin,
                .cachedProcessCorners = &cachedProcessCorners,
                .cellDirections = std::span<const core::Vector3Double>(surfaceGrid.cellDirections),
                .filterWidthMeters = texelSpacingMeters,
            },
            elevationMeters, &resolvedProcessSample, &hasResolvedProcessSample);
        engine::surfaceExplorer::applyGeologicalSurfaceOpticsOverlay(
            relief.processFields, relief.cellPlasticDamages, relief.cellLiquidMassFractions, &relief.hydrosphere,
            relief.hasAuthoritativeSurfaceWater, location.vertexCellIndices, location.barycentricWeights, unitDirection,
            safeRadiusMeters, relief.planetSeed, elevationMeters, macroBaseElevationMeters, skinTemperatureKelvin,
            texelSpacingMeters, matteAlbedoRgb, &sampledOpticalProperties,
            hasResolvedProcessSample ? &resolvedProcessSample : nullptr, landformEvaluation.combinedSlopeMagnitude,
            landformEvaluation.applied ? &landformEvaluation : nullptr);
    }

    applyGuardedGlobeTileBasaltAndCraters(
        authoritativeRelief, directionCore, unitDirection, location.nearestCellIndex, location.vertexCellIndices,
        location.barycentricWeights, safeRadiusMeters, texelSpacingMeters, hasCraters, activeRegionalCraters,
        endBandIndex, includeGardenedRegolith, sampledOpticalProperties, elevationMeters, matteAlbedoRgb);

    const double bedrockElevationMeters = elevationMeters;
    double surfaceElevationMeters = elevationMeters;
    float dryLandMask = 1.0f;
    float liquidWaterMask = 0.0f;
    if (relief.hasAuthoritativeSurfaceWater) {
        engine::surfaceExplorer::OceanAndSeaIceSurfaceDecomposition oceanDecomposition{};
        engine::surfaceExplorer::applyOceanAndSeaIceSurfaceOverlay(
            relief.hydrosphere, location.vertexCellIndices, location.barycentricWeights, unitDirection,
            safeRadiusMeters, relief.planetSeed, skinTemperatureKelvin, elevationMeters, &matteAlbedoRgb,
            texelSpacingMeters, &oceanDecomposition, &sampledOpticalProperties);
        if (!oceanDecomposition.hasWater && landformEvaluation.hasRegionalLakeSurface) {
            const double effectiveRegionalLakeDepthMeters =
                engine::surfaceExplorer::computeEffectiveRegionalPondedWaterDepthMeters(
                    landformEvaluation.hasRegionalLakeSurface, landformEvaluation.regionalLakeSurfaceElevationMeters,
                    elevationMeters);
            if (effectiveRegionalLakeDepthMeters > 0.0) {
                engine::surfaceExplorer::applyRegionalPondedWaterSurfaceOverlay(
                    effectiveRegionalLakeDepthMeters, skinTemperatureKelvin, elevationMeters, &matteAlbedoRgb,
                    &oceanDecomposition, &sampledOpticalProperties);
            }
        }
        if (oceanDecomposition.hasWater) {
            dryLandMask = 0.0f;
            const double effectiveSeaIceCover =
                static_cast<double>(oceanDecomposition.seaIceConcentrationFraction) * (1.0 - resolvedFloeWeight) +
                static_cast<double>(oceanDecomposition.seaIceBlendWeight) * resolvedFloeWeight;
            liquidWaterMask = static_cast<float>(std::clamp(1.0 - effectiveSeaIceCover, 0.0, 1.0));
            surfaceElevationMeters = oceanDecomposition.waterSurfaceReferenceElevationMeters +
                                     resolvedFloeWeight * oceanDecomposition.seaIceFreeboardDeltaMeters;
        } else {
            surfaceElevationMeters = elevationMeters;
        }
    }
    return UnpackedGlobeTexelSample{
        .surfaceElevationMeters = static_cast<float>(surfaceElevationMeters),
        .bedrockElevationMeters = static_cast<float>(bedrockElevationMeters),
        .skinTemperatureKelvin = static_cast<float>(std::max(0.0, skinTemperatureKelvin)),
        .liquidWaterMask = liquidWaterMask,
        .dryLandMask = dryLandMask,
        .linearMatteAlbedoRgb = matteAlbedoRgb,
    };
}

} // namespace

BakedGlobeTileData bakeGlobeTile(const engine::surfaceExplorer::AuthoritativeCrustalReliefData& authoritativeRelief,
                                 const GlobeTileKey& tileKey, std::uint64_t sourceRevision,
                                 double meanSurfaceRadiusMeters, core::WorkQueue* workQueue) {
    BakedGlobeTileData bakedTile{};
    bakedTile.key = tileKey;
    bakedTile.sourceRevision = sourceRevision;
    const double safeRadiusMeters = meanSurfaceRadiusMeters > 1.0 ? meanSurfaceRadiusMeters : 6.371e6;
    const double texelSpacingMeters = computeGlobeTileTexelSpacingMeters(tileKey.levelOfDetail, safeRadiusMeters);
    bakedTile.texelSpacingMeters = static_cast<float>(texelSpacingMeters);
    bakedTile.albedoAndDryLandMaskRgba8.resize(globeTileTexelCountPerSlice * 4U, 0U);
    bakedTile.elevationThermalWaterHalf4.resize(globeTileTexelCountPerSlice * 4U, 0U);
    const auto& relief = authoritativeRelief.relief;
    if (!relief.grid || relief.grid->totalCellCount == 0U) {
        return bakedTile;
    }

    const auto& surfaceGrid = *relief.grid;
    const bool hasCraters =
        relief.impactCatalog && relief.impactSpatialIndex && relief.impactSpatialIndex->hasAnyActiveCraters;
    const std::uint32_t endBandIndex = selectGlobeTileNyquistCraterEndBandIndex(texelSpacingMeters);
    const bool includeGardenedRegolith = texelSpacingMeters < globeTileGardenedRegolithCutoffSpacingMeters;
    simulation::crustalImpacts::RegionalImpactCraterSet regionalCraters{};
    if (hasCraters) {
        prepareGlobeTileRegionalImpactCraters(authoritativeRelief, tileKey, safeRadiusMeters, endBandIndex,
                                              regionalCraters);
    }
    const simulation::crustalImpacts::RegionalImpactCraterSet* activeRegionalCraters =
        regionalCraters.valid ? &regionalCraters : nullptr;

    std::vector<UnpackedGlobeTexelSample> unpackedSamples(globeTileTexelCountPerSlice);
    std::array<double, bakeStripCount> stripMinimumElevations{};
    std::array<double, bakeStripCount> stripMaximumElevations{};
    stripMinimumElevations.fill(std::numeric_limits<double>::infinity());
    stripMaximumElevations.fill(-std::numeric_limits<double>::infinity());
    const double resolvedFloeWeight = smoothUnitStep(400.0, 80.0, texelSpacingMeters);

    const auto evaluateStrip = [&](std::size_t stripIndex) noexcept {
        std::uint32_t hintTriangleIndex = std::numeric_limits<std::uint32_t>::max();
        std::uint32_t cachedProcessTriangleIndex = std::numeric_limits<std::uint32_t>::max();
        std::array<engine::surfaceExplorer::SurfaceProcessPointSample, 3U> cachedProcessCorners{};
        double minimumElevation = std::numeric_limits<double>::infinity();
        double maximumElevation = -std::numeric_limits<double>::infinity();
        const std::uint32_t startRow = static_cast<std::uint32_t>(stripIndex) * bakeRowsPerStrip;
        const std::uint32_t endRow = startRow + bakeRowsPerStrip;
        for (std::uint32_t texelRow = startRow; texelRow < endRow; ++texelRow) {
            const std::size_t rowOffset = static_cast<std::size_t>(texelRow) * globeTileTotalTexelsPerSide;
            for (std::uint32_t texelColumn = 0U; texelColumn < globeTileTotalTexelsPerSide; ++texelColumn) {
                const glm::dvec3 unitDirection = computeGlobeTileTexelUnitDirection(tileKey, texelColumn, texelRow);
                const UnpackedGlobeTexelSample sample = evaluateGlobeTileTexel(
                    authoritativeRelief, surfaceGrid, unitDirection, safeRadiusMeters, texelSpacingMeters,
                    resolvedFloeWeight, hasCraters, activeRegionalCraters, endBandIndex, includeGardenedRegolith,
                    hintTriangleIndex, cachedProcessTriangleIndex, cachedProcessCorners);
                if (std::isfinite(sample.surfaceElevationMeters)) {
                    minimumElevation = std::min(minimumElevation, static_cast<double>(sample.surfaceElevationMeters));
                    maximumElevation = std::max(maximumElevation, static_cast<double>(sample.surfaceElevationMeters));
                }
                if (std::isfinite(sample.bedrockElevationMeters)) {
                    minimumElevation = std::min(minimumElevation, static_cast<double>(sample.bedrockElevationMeters));
                    maximumElevation = std::max(maximumElevation, static_cast<double>(sample.bedrockElevationMeters));
                }
                unpackedSamples[rowOffset + texelColumn] = sample;
            }
        }
        stripMinimumElevations[stripIndex] = minimumElevation;
        stripMaximumElevations[stripIndex] = maximumElevation;
    };

    if (workQueue != nullptr && workQueue->threadCount() > 1U) {
        workQueue->runBatch(bakeStripCount, evaluateStrip);
    } else {
        for (std::size_t stripIndex = 0U; stripIndex < bakeStripCount; ++stripIndex) {
            evaluateStrip(stripIndex);
        }
    }

    double globalMinimumElevation = std::numeric_limits<double>::infinity();
    double globalMaximumElevation = -std::numeric_limits<double>::infinity();
    for (std::size_t stripIndex = 0U; stripIndex < bakeStripCount; ++stripIndex) {
        globalMinimumElevation = std::min(globalMinimumElevation, stripMinimumElevations[stripIndex]);
        globalMaximumElevation = std::max(globalMaximumElevation, stripMaximumElevations[stripIndex]);
    }
    const float baseElevationMeters = (std::isfinite(globalMinimumElevation) && std::isfinite(globalMaximumElevation))
                                          ? static_cast<float>(0.5 * (globalMinimumElevation + globalMaximumElevation))
                                          : 0.0f;
    encodeBakedGlobeTileTexels(unpackedSamples, baseElevationMeters, bakedTile);
    return bakedTile;
}

} // namespace derivean::render::world
