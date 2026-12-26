#pragma once

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "regional-surface-geometry/fn/PackSurfaceChunkMagmaCrust.hpp"
#include "regional-surface-geometry/fn/PackSurfaceTemperatureAndAttributes.hpp"
#include "surface-chunk-cache/fn/BakeContinuousHeightfieldChunk.hpp"
#include "surface-chunk-cache/fn/BakeSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/fn/SampleDynamicFlowCellInternal.hpp"
#include "surface-chunk-cache/schema/CachedDynamicChunkBase.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateCachedMagmaCrust.hpp"
#include "surface-relief/fn/EvaluateMagmaCrustVoronoi.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::render::world {

inline CachedDynamicMagmaHeightfieldVertex buildDynamicMagmaHeightfieldVertex(
    const engine::surfaceExplorer::SurfaceMaterialSample& baseSample,
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow, glm::dvec3 surfaceDirectionUnit,
    double spacingMeters, std::uint64_t planetaryCrustSeed) noexcept {
    const double radiusMeters = localFlow.planetRadiusMeters > 0.0 ? localFlow.planetRadiusMeters : 6'371'000.0;
    const std::uint64_t resolvedSeed = localFlow.worldCrustSeed != 0U ? localFlow.worldCrustSeed : planetaryCrustSeed;
    return CachedDynamicMagmaHeightfieldVertex{
        .voronoiHits = engine::surfaceExplorer::precomputeMagmaCrustVoronoiHits(surfaceDirectionUnit, radiusMeters,
                                                                                resolvedSeed, spacingMeters),
        .mobileFluidDepthMeters = baseSample.mobileFluidDepthMeters,
        .liquidMassFraction = baseSample.liquidMassFraction,
        .solidusTemperatureKelvin = baseSample.solidusTemperatureKelvin,
        .liquidusTemperatureKelvin = baseSample.liquidusTemperatureKelvin,
        .meltPercolationThreshold = baseSample.meltPercolationThreshold,
        .hasNearbyMoltenFluid = baseSample.hasNearbyMoltenFluid,
    };
}

inline void bakeDynamicMagmaHeightfieldFromStaticBase(
    CachedSurfaceChunkGeometry& output, const CachedDynamicChunkBase& base,
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow,
    const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary, double radiusMeters) {
    using namespace engine::surfaceExplorer;
    constexpr int cellsPerSide = static_cast<int>(cellsPerSurfaceChunkSide);
    const double spacingMeters = static_cast<double>(base.chunk.z) / static_cast<double>(cellsPerSide);
    const double resolvedRadiusMeters =
        radiusMeters > 0.0 ? radiusMeters
                           : (planetary != nullptr ? planetary->referenceRadiusMeters : localFlow.planetRadiusMeters);
    const std::uint64_t planetarySeed =
        planetary != nullptr ? derivePlanetaryBasaltCrustSeed(planetary->planetSeed) : 0U;
    const std::uint64_t resolvedSeed = localFlow.worldCrustSeed != 0U ? localFlow.worldCrustSeed : planetarySeed;
    const double elapsedSeconds =
        (std::isfinite(localFlow.sessionElapsedSeconds) && localFlow.sessionElapsedSeconds > 0.0)
            ? localFlow.sessionElapsedSeconds
            : 0.0;
    const bool flowCrustActive = !localFlow.useUniformAmbientShaderCooling && localFlow.planetRadiusMeters > 0.0 &&
                                 localFlow.ambientSkinSolidusKelvin > 0.0 &&
                                 localFlow.ambientSkinLiquidusKelvin > localFlow.ambientSkinSolidusKelvin;
    const bool planetaryCrustEnabled =
        (planetary != nullptr && planetary->hasAuthoritativeMoltenSurface) || flowCrustActive;

    std::array<float, continuousHeightfieldPaddedElevationCount + 3U> primaryElevations{};
    std::array<float, continuousHeightfieldVertexCount + 3U> primaryTemperatures{};
    std::array<float, continuousHeightfieldVertexCount + 3U> primaryAlbedos{};
    PackedAlbedoCache albedoCache{};
    SurfaceChunkMagmaCrustAccumulator magmaCrustAccumulator{};

    const auto applyOuterPlanetaryMagmaCrust =
        [&](const DynamicFlowCellTemplate& vertexTemplate, const CachedDynamicMagmaHeightfieldVertex& magmaVertex,
            bool ghostBorderOnly, double& elevationInOut, float& temperatureInOut, glm::vec3& albedoInOut,
            AppliedMagmaCrustVertexSummary* summaryOut = nullptr) noexcept -> float {
        if (summaryOut != nullptr) {
            *summaryOut = {};
        }
        if (!planetaryCrustEnabled) {
            return 0.0f;
        }
        const bool hasSampleWindow = magmaVertex.solidusTemperatureKelvin > 0.0f &&
                                     magmaVertex.liquidusTemperatureKelvin > magmaVertex.solidusTemperatureKelvin;
        const double resolvedSolidus = hasSampleWindow ? static_cast<double>(magmaVertex.solidusTemperatureKelvin)
                                                       : localFlow.ambientSkinSolidusKelvin;
        const double resolvedLiquidus = hasSampleWindow ? static_cast<double>(magmaVertex.liquidusTemperatureKelvin)
                                                        : localFlow.ambientSkinLiquidusKelvin;
        const double resolvedPercolation =
            (magmaVertex.meltPercolationThreshold > 0.0f && magmaVertex.meltPercolationThreshold < 1.0f)
                ? static_cast<double>(magmaVertex.meltPercolationThreshold)
                : std::clamp(localFlow.ambientSkinPercolationThreshold, 0.05, 0.95);
        const double baseBulkCandidate =
            detail::resolveTemplateOuterBulkTemperatureKelvin(vertexTemplate, temperatureInOut);
        const double resolvedBulk = resolveAuthoritativeMoltenBulkTemperatureKelvin(
            baseBulkCandidate, resolvedSolidus, resolvedLiquidus,
            static_cast<double>(magmaVertex.mobileFluidDepthMeters),
            static_cast<double>(magmaVertex.liquidMassFraction), resolvedPercolation);
        if (ghostBorderOnly) {
            elevationInOut += evaluateCachedMagmaCrustElevationDelta(
                magmaVertex.voronoiHits, resolvedBulk, resolvedSolidus, resolvedLiquidus,
                static_cast<double>(magmaVertex.mobileFluidDepthMeters),
                static_cast<double>(magmaVertex.liquidMassFraction), resolvedPercolation, elapsedSeconds, spacingMeters,
                magmaVertex.hasNearbyMoltenFluid);
            return 0.0f;
        }
        float outerCrustWeight = 0.0f;
        float outerMoltenPlateWeight = 0.0f;
        static_cast<void>(applyCachedMagmaCrustToSurfaceValues(
            magmaVertex.voronoiHits, vertexTemplate.surfaceDirectionUnit, resolvedRadiusMeters, resolvedSeed,
            spacingMeters, resolvedBulk, resolvedSolidus, resolvedLiquidus,
            static_cast<double>(magmaVertex.mobileFluidDepthMeters),
            static_cast<double>(magmaVertex.liquidMassFraction), resolvedPercolation, elapsedSeconds,
            magmaVertex.hasNearbyMoltenFluid, elevationInOut, temperatureInOut, albedoInOut, &outerCrustWeight,
            &outerMoltenPlateWeight));
        if (summaryOut != nullptr) {
            summaryOut->moltenPlateWeight = outerMoltenPlateWeight;
            summaryOut->bulkTemperatureKelvin = static_cast<float>(resolvedBulk);
        }
        return outerCrustWeight;
    };

    for (std::size_t paddedRow = 0U; paddedRow < heightfieldPaddedVerticesPerSide; ++paddedRow) {
        const int gridRow = static_cast<int>(paddedRow) - 1;
        const bool interiorRow = gridRow >= 0 && gridRow <= cellsPerSide;
        for (std::size_t paddedColumn = 0U; paddedColumn < heightfieldPaddedVerticesPerSide; ++paddedColumn) {
            const int gridColumn = static_cast<int>(paddedColumn) - 1;
            const bool interiorColumn = gridColumn >= 0 && gridColumn <= cellsPerSide;
            if (!(interiorRow || interiorColumn)) {
                continue;
            }
            const bool ghostBorderOnly = !(interiorRow && interiorColumn);
            const std::size_t paddedIndex = paddedRow * heightfieldPaddedVerticesPerSide + paddedColumn;
            const DynamicFlowCellTemplate& vertexTemplate = base.continuousHeightfieldTemplates[paddedIndex];
            const CachedDynamicMagmaHeightfieldVertex& magmaVertex =
                base.continuousHeightfieldMagmaVertices[paddedIndex];

            double elevationMeters = vertexTemplate.baseElevationMeters;
            float temperatureKelvin = vertexTemplate.baseTemperatureKelvin;
            glm::vec3 albedoRgb = vertexTemplate.baseMatteAlbedoRgb;
            bool appliedLocalFlow = false;
            float volcanicOverlayCoverage = 0.0f;
            AppliedMagmaCrustVertexSummary magmaCrustSummary{};

            if (vertexTemplate.southWestIndex != invalidLocalFlowCellIndex) {
                double patchElevation = 0.0;
                const BlendedShorelineOverlayAttributes blended =
                    detail::sampleFlowTemplateAttributes(localFlow, vertexTemplate, patchElevation);
                float patchTemperature = blended.temperatureKelvin;
                glm::vec3 patchAlbedo = blended.matteAlbedoRgb;
                float patchMoltenPlateWeight = 0.0f;
                if (flowCrustActive && static_cast<double>(blended.mobileDepthMeters) > magmaCrustMinimumDepthMeters) {
                    if (ghostBorderOnly) {
                        patchElevation += evaluateCachedMagmaCrustElevationDelta(
                            magmaVertex.voronoiHits, static_cast<double>(blended.bulkTemperatureKelvin),
                            localFlow.ambientSkinSolidusKelvin, localFlow.ambientSkinLiquidusKelvin,
                            static_cast<double>(blended.mobileDepthMeters),
                            static_cast<double>(blended.liquidMassFraction), localFlow.ambientSkinPercolationThreshold,
                            elapsedSeconds, spacingMeters, false);
                    } else {
                        static_cast<void>(applyCachedMagmaCrustToSurfaceValues(
                            magmaVertex.voronoiHits, vertexTemplate.surfaceDirectionUnit, localFlow.planetRadiusMeters,
                            resolvedSeed, spacingMeters, static_cast<double>(blended.bulkTemperatureKelvin),
                            localFlow.ambientSkinSolidusKelvin, localFlow.ambientSkinLiquidusKelvin,
                            static_cast<double>(blended.mobileDepthMeters),
                            static_cast<double>(blended.liquidMassFraction), localFlow.ambientSkinPercolationThreshold,
                            elapsedSeconds, false, patchElevation, patchTemperature, patchAlbedo, nullptr,
                            &patchMoltenPlateWeight));
                    }
                }
                const double blendWeight = resolveLocalFlowOverlayBlendWeight(
                    localFlow, blended, static_cast<double>(vertexTemplate.blendWeight));
                if (blendWeight > 0.0) {
                    double outerBaseElevation = elevationMeters;
                    float outerBaseTemperature = temperatureKelvin;
                    glm::vec3 outerBaseAlbedo = albedoRgb;
                    float outerCrustWeight = 0.0f;
                    AppliedMagmaCrustVertexSummary outerSummary{};
                    if (blendWeight < 1.0) {
                        outerCrustWeight = applyOuterPlanetaryMagmaCrust(
                            vertexTemplate, magmaVertex, ghostBorderOnly, outerBaseElevation, outerBaseTemperature,
                            outerBaseAlbedo, ghostBorderOnly ? nullptr : &outerSummary);
                    }
                    elevationMeters = outerBaseElevation + blendWeight * (patchElevation - outerBaseElevation);
                    if (!ghostBorderOnly) {
                        const float blendFloat = static_cast<float>(blendWeight);
                        temperatureKelvin =
                            outerBaseTemperature + blendFloat * (patchTemperature - outerBaseTemperature);
                        albedoRgb = outerBaseAlbedo + blendFloat * (patchAlbedo - outerBaseAlbedo);
                        volcanicOverlayCoverage =
                            blendFloat + (1.0f - blendFloat) * std::clamp(outerCrustWeight, 0.0f, 1.0f);
                        const float combinedMoltenWeight =
                            blendFloat * patchMoltenPlateWeight + (1.0f - blendFloat) * outerSummary.moltenPlateWeight;
                        magmaCrustSummary.moltenPlateWeight = combinedMoltenWeight;
                        if (combinedMoltenWeight > 1.0e-4f) {
                            magmaCrustSummary.bulkTemperatureKelvin =
                                (blendFloat * patchMoltenPlateWeight * blended.bulkTemperatureKelvin +
                                 (1.0f - blendFloat) * outerSummary.moltenPlateWeight *
                                     outerSummary.bulkTemperatureKelvin) /
                                combinedMoltenWeight;
                        }
                    }
                    appliedLocalFlow = true;
                }
            }

            if (!appliedLocalFlow) {
                volcanicOverlayCoverage = applyOuterPlanetaryMagmaCrust(vertexTemplate, magmaVertex, ghostBorderOnly,
                                                                        elevationMeters, temperatureKelvin, albedoRgb,
                                                                        ghostBorderOnly ? nullptr : &magmaCrustSummary);
            }

            primaryElevations[paddedIndex] = static_cast<float>(elevationMeters);
            if (!ghostBorderOnly) {
                accumulateSurfaceChunkMagmaCrustVertex(magmaCrustAccumulator, gridRow, gridColumn, magmaCrustSummary);
                const std::size_t vertexIndex = static_cast<std::size_t>(gridRow) * heightfieldVerticesPerSide +
                                                static_cast<std::size_t>(gridColumn);
                const SurfaceOpticalProperties vertexOpticalProperties =
                    volcanicOverlayCoverage > 0.0f
                        ? applyVolcanicOverlaySurfaceOpticalProperties(vertexTemplate.baseOpticalProperties,
                                                                       volcanicOverlayCoverage, temperatureKelvin)
                        : sanitizeSurfaceOpticalProperties(vertexTemplate.baseOpticalProperties, temperatureKelvin);
                primaryTemperatures[vertexIndex] = packSurfaceTemperatureAndAttributesToSafeFloat(
                    temperatureKelvin, vertexOpticalProperties,
                    isAuthoritativeMoltenMagmaPlateVertex(magmaCrustSummary));
                primaryAlbedos[vertexIndex] = albedoCache.pack(albedoRgb, 0.0f, vertexOpticalProperties.snowIceCover);
            }
        }
    }

    writeSurfaceChunkMagmaCrustPadding(magmaCrustAccumulator, primaryAlbedos);
    commitContinuousHeightfieldRoofWords(output, base.chunk, primaryElevations, primaryTemperatures, primaryAlbedos,
                                         base.geologicalStructureWord);
    updateEstimatedSurfaceChunkBytes(output);
}

} // namespace derivean::render::world
