#pragma once

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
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

[[nodiscard]] inline bool dynamicMagmaChunkCanPrecomputeVoronoi(
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow) noexcept {
    return localFlow.fluidKind == engine::surfaceExplorer::SurfaceFlowFluidKind::Magma &&
           !localFlow.useUniformAmbientShaderCooling && localFlow.planetRadiusMeters > 0.0 &&
           localFlow.ambientSkinSolidusKelvin > 0.0 &&
           localFlow.ambientSkinLiquidusKelvin > localFlow.ambientSkinSolidusKelvin;
}

inline void populateDynamicMagmaVoronoiHits(CachedDynamicChunkBase& baseInOut,
                                            const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow) {
    baseInOut.interiorMagmaVoronoiHits.clear();
    baseInOut.cornerMagmaVoronoiHits.clear();
    baseInOut.borderMagmaVoronoiHits.clear();
    if (!dynamicMagmaChunkCanPrecomputeVoronoi(localFlow)) {
        return;
    }
    const auto populate = [&](auto& hitsOut, const auto& templates, auto readDirection) {
        hitsOut.resize(templates.size());
        for (std::size_t index = 0U; index < templates.size(); ++index) {
            hitsOut[index] = engine::surfaceExplorer::precomputeMagmaCrustVoronoiHits(
                readDirection(templates[index]), localFlow.planetRadiusMeters, localFlow.worldCrustSeed, 0.25);
        }
    };
    populate(baseInOut.interiorMagmaVoronoiHits, baseInOut.interiorTemplates,
             [](const DynamicFlowCellTemplate& item) noexcept {
                 return item.surfaceDirectionUnit;
             });
    populate(baseInOut.cornerMagmaVoronoiHits, baseInOut.cornerTemplates,
             [](const DynamicFlowCellTemplate& item) noexcept {
                 return item.surfaceDirectionUnit;
             });
    populate(baseInOut.borderMagmaVoronoiHits, baseInOut.borderTemplates,
             [](const DynamicFlowBorderTemplate& item) noexcept {
                 return item.flowTemplate.surfaceDirectionUnit;
             });
}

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

    const auto applyOuterPlanetaryMagmaCrust = [&](const DynamicFlowCellTemplate& vertexTemplate,
                                                   const CachedDynamicMagmaHeightfieldVertex& magmaVertex,
                                                   bool ghostBorderOnly, double& elevationInOut,
                                                   float& temperatureInOut, glm::vec3& albedoInOut) noexcept -> float {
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
        static_cast<void>(applyCachedMagmaCrustToSurfaceValues(
            magmaVertex.voronoiHits, vertexTemplate.surfaceDirectionUnit, resolvedRadiusMeters, resolvedSeed,
            spacingMeters, resolvedBulk, resolvedSolidus, resolvedLiquidus,
            static_cast<double>(magmaVertex.mobileFluidDepthMeters),
            static_cast<double>(magmaVertex.liquidMassFraction), resolvedPercolation, elapsedSeconds,
            magmaVertex.hasNearbyMoltenFluid, elevationInOut, temperatureInOut, albedoInOut, &outerCrustWeight));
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

            if (vertexTemplate.southWestIndex != invalidLocalFlowCellIndex) {
                double patchElevation = 0.0;
                const BlendedShorelineOverlayAttributes blended =
                    detail::sampleFlowTemplateAttributes(localFlow, vertexTemplate, patchElevation);
                float patchTemperature = blended.temperatureKelvin;
                glm::vec3 patchAlbedo = blended.matteAlbedoRgb;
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
                            elapsedSeconds, false, patchElevation, patchTemperature, patchAlbedo));
                    }
                }
                const double blendWeight = resolveLocalFlowOverlayBlendWeight(
                    localFlow, blended, static_cast<double>(vertexTemplate.blendWeight));
                if (blendWeight > 0.0) {
                    double outerBaseElevation = elevationMeters;
                    float outerBaseTemperature = temperatureKelvin;
                    glm::vec3 outerBaseAlbedo = albedoRgb;
                    float outerCrustWeight = 0.0f;
                    if (blendWeight < 1.0) {
                        outerCrustWeight =
                            applyOuterPlanetaryMagmaCrust(vertexTemplate, magmaVertex, ghostBorderOnly,
                                                          outerBaseElevation, outerBaseTemperature, outerBaseAlbedo);
                    }
                    elevationMeters = outerBaseElevation + blendWeight * (patchElevation - outerBaseElevation);
                    if (!ghostBorderOnly) {
                        const float blendFloat = static_cast<float>(blendWeight);
                        temperatureKelvin =
                            outerBaseTemperature + blendFloat * (patchTemperature - outerBaseTemperature);
                        albedoRgb = outerBaseAlbedo + blendFloat * (patchAlbedo - outerBaseAlbedo);
                        volcanicOverlayCoverage =
                            blendFloat + (1.0f - blendFloat) * std::clamp(outerCrustWeight, 0.0f, 1.0f);
                    }
                    appliedLocalFlow = true;
                }
            }

            if (!appliedLocalFlow) {
                volcanicOverlayCoverage = applyOuterPlanetaryMagmaCrust(vertexTemplate, magmaVertex, ghostBorderOnly,
                                                                        elevationMeters, temperatureKelvin, albedoRgb);
            }

            primaryElevations[paddedIndex] = static_cast<float>(elevationMeters);
            if (!ghostBorderOnly) {
                const std::size_t vertexIndex = static_cast<std::size_t>(gridRow) * heightfieldVerticesPerSide +
                                                static_cast<std::size_t>(gridColumn);
                const SurfaceOpticalProperties vertexOpticalProperties =
                    volcanicOverlayCoverage > 0.0f
                        ? applyVolcanicOverlaySurfaceOpticalProperties(vertexTemplate.baseOpticalProperties,
                                                                       volcanicOverlayCoverage, temperatureKelvin)
                        : sanitizeSurfaceOpticalProperties(vertexTemplate.baseOpticalProperties, temperatureKelvin);
                primaryTemperatures[vertexIndex] =
                    packSurfaceTemperatureAndAttributesToSafeFloat(temperatureKelvin, vertexOpticalProperties);
                primaryAlbedos[vertexIndex] =
                    albedoCache.pack(albedoRgb, 0.0f, false, vertexOpticalProperties.snowIceCover);
            }
        }
    }

    commitContinuousHeightfieldRoofWords(output, base.chunk, primaryElevations, primaryTemperatures, primaryAlbedos);
    updateEstimatedSurfaceChunkBytes(output);
}

} // namespace derivean::render::world
