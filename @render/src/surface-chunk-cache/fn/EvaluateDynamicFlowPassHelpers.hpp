#pragma once

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "regional-surface-geometry/fn/PackSurfaceTemperatureAndAttributes.hpp"
#include "surface-chunk-cache/fn/BakeContinuousHeightfieldChunk.hpp"
#include "surface-chunk-cache/fn/BakeDynamicWaterFromStaticBase.hpp"
#include "surface-chunk-cache/fn/BakeSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/fn/BuildTranslucentWaterChunkOverlay.hpp"
#include "surface-chunk-cache/fn/SampleDynamicFlowCell.hpp"
#include "surface-chunk-cache/fn/SampleDynamicFlowCellInternal.hpp"
#include "surface-chunk-cache/schema/CachedDynamicChunkBase.hpp"
#include "surface-relief/fn/EvaluateCachedMagmaCrust.hpp"
#include "surface-relief/fn/EvaluateMagmaCrustVoronoi.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"

#include <array>
#include <cstddef>
#include <vector>

namespace derivean::render::world {

inline SampledSurfaceCell evaluateFastDynamicMagmaCell(
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow, const DynamicFlowCellTemplate& cellTemplate,
    const SampledSurfaceCell& baseCell, const engine::surfaceExplorer::CachedMagmaCrustVoronoiHits& cachedHits,
    PackedAlbedoCache& albedoCache) noexcept {
    using namespace engine::surfaceExplorer;
    const double radiusMeters = localFlow.planetRadiusMeters;
    const double solidus = localFlow.ambientSkinSolidusKelvin;
    const double liquidus = localFlow.ambientSkinLiquidusKelvin;
    const double percolation = localFlow.ambientSkinPercolationThreshold;
    const double elapsed = localFlow.sessionElapsedSeconds;
    const std::uint64_t seed = localFlow.worldCrustSeed;
    if (cellTemplate.southWestIndex == invalidLocalFlowCellIndex) {
        SampledSurfaceCell outerCell = baseCell;
        double outerElevation = cellTemplate.baseElevationMeters;
        const double outerBulk =
            detail::resolveTemplateOuterBulkTemperatureKelvin(cellTemplate, outerCell.surfaceTemperatureKelvin);
        if (applyCachedMagmaCrustToSurfaceValues(cachedHits, cellTemplate.surfaceDirectionUnit, radiusMeters, seed,
                                                 0.25, outerBulk, solidus, liquidus, 1.0, 1.0, percolation, elapsed,
                                                 true, outerElevation, outerCell.surfaceTemperatureKelvin,
                                                 outerCell.matteAlbedoRgb)) {
            outerCell.column = makeSurfaceVoxelColumn(outerElevation);
            outerCell.packedMatteAlbedo = albedoCache.pack(outerCell.matteAlbedoRgb);
            outerCell.stratigraphy = StratigraphicWallProfile{};
        }
        return outerCell;
    }
    double patchElevation = 0.0;
    const BlendedShorelineOverlayAttributes blended =
        detail::sampleFlowTemplateAttributes(localFlow, cellTemplate, patchElevation);
    float patchTemperature = blended.temperatureKelvin;
    glm::vec3 patchAlbedo = blended.matteAlbedoRgb;
    if (static_cast<double>(blended.mobileDepthMeters) > magmaCrustMinimumDepthMeters) {
        static_cast<void>(applyCachedMagmaCrustToSurfaceValues(
            cachedHits, cellTemplate.surfaceDirectionUnit, radiusMeters, seed, 0.25,
            static_cast<double>(blended.bulkTemperatureKelvin), solidus, liquidus,
            static_cast<double>(blended.mobileDepthMeters), static_cast<double>(blended.liquidMassFraction),
            percolation, elapsed, false, patchElevation, patchTemperature, patchAlbedo));
    }
    const double effectiveBlend =
        resolveLocalFlowOverlayBlendWeight(localFlow, blended, static_cast<double>(cellTemplate.blendWeight));
    if (!(effectiveBlend > 0.0)) {
        SampledSurfaceCell dryCell = baseCell;
        if (dryCell.packedMatteAlbedo == 0.0f) {
            dryCell.packedMatteAlbedo = albedoCache.pack(dryCell.matteAlbedoRgb, 0.0f, false);
        }
        return dryCell;
    }
    double finalElevation = patchElevation;
    float finalTemperature = patchTemperature;
    glm::vec3 finalAlbedo = patchAlbedo;
    const float blendFloat = static_cast<float>(effectiveBlend);
    if (blendFloat < 1.0f) {
        double outerElevation = cellTemplate.baseElevationMeters;
        float outerTemperature = cellTemplate.baseTemperatureKelvin;
        glm::vec3 outerAlbedo = cellTemplate.baseMatteAlbedoRgb;
        const double outerBulk = detail::resolveTemplateOuterBulkTemperatureKelvin(cellTemplate, outerTemperature);
        static_cast<void>(applyCachedMagmaCrustToSurfaceValues(
            cachedHits, cellTemplate.surfaceDirectionUnit, radiusMeters, seed, 0.25, outerBulk, solidus, liquidus, 1.0,
            1.0, percolation, elapsed, true, outerElevation, outerTemperature, outerAlbedo));
        finalElevation = outerElevation + effectiveBlend * (patchElevation - outerElevation);
        finalTemperature = outerTemperature + blendFloat * (patchTemperature - outerTemperature);
        finalAlbedo = outerAlbedo + blendFloat * (patchAlbedo - outerAlbedo);
    }
    return SampledSurfaceCell{
        .column = makeSurfaceVoxelColumn(finalElevation),
        .surfaceTemperatureKelvin = finalTemperature,
        .matteAlbedoRgb = finalAlbedo,
        .packedMatteAlbedo = albedoCache.pack(finalAlbedo),
    };
}

inline float evaluateFastDynamicMagmaCornerElevationMeters(
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow, const DynamicFlowCellTemplate& cornerTemplate,
    const engine::surfaceExplorer::CachedMagmaCrustVoronoiHits& cachedHits) noexcept {
    using namespace engine::surfaceExplorer;
    if (cornerTemplate.southWestIndex == invalidLocalFlowCellIndex) {
        const double outerBulk =
            detail::resolveTemplateOuterBulkTemperatureKelvin(cornerTemplate, cornerTemplate.baseTemperatureKelvin);
        const double delta = evaluateCachedMagmaCrustElevationDelta(
            cachedHits, outerBulk, localFlow.ambientSkinSolidusKelvin, localFlow.ambientSkinLiquidusKelvin, 1.0, 1.0,
            localFlow.ambientSkinPercolationThreshold, localFlow.sessionElapsedSeconds, 0.25, true);
        return static_cast<float>(cornerTemplate.baseElevationMeters + delta);
    }
    double patchElevation = 0.0;
    const BlendedShorelineOverlayAttributes blended =
        detail::sampleFlowTemplateAttributes(localFlow, cornerTemplate, patchElevation);
    patchElevation += evaluateCachedMagmaCrustElevationDelta(
        cachedHits, static_cast<double>(blended.bulkTemperatureKelvin), localFlow.ambientSkinSolidusKelvin,
        localFlow.ambientSkinLiquidusKelvin, static_cast<double>(blended.mobileDepthMeters),
        static_cast<double>(blended.liquidMassFraction), localFlow.ambientSkinPercolationThreshold,
        localFlow.sessionElapsedSeconds, 0.25, false);
    const double blendDouble =
        resolveLocalFlowOverlayBlendWeight(localFlow, blended, static_cast<double>(cornerTemplate.blendWeight));
    if (!(blendDouble > 0.0)) {
        return static_cast<float>(cornerTemplate.baseElevationMeters);
    }
    double outerBaseElevation = cornerTemplate.baseElevationMeters;
    if (blendDouble < 1.0) {
        const double outerBulk =
            detail::resolveTemplateOuterBulkTemperatureKelvin(cornerTemplate, cornerTemplate.baseTemperatureKelvin);
        outerBaseElevation += evaluateCachedMagmaCrustElevationDelta(
            cachedHits, outerBulk, localFlow.ambientSkinSolidusKelvin, localFlow.ambientSkinLiquidusKelvin, 1.0, 1.0,
            localFlow.ambientSkinPercolationThreshold, localFlow.sessionElapsedSeconds, 0.25, true);
    }
    return static_cast<float>(outerBaseElevation + blendDouble * (patchElevation - outerBaseElevation));
}

inline void evaluateDynamicFlowChunkCornerGrid(const CachedDynamicChunkBase& base,
                                               const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow,
                                               bool separateTranslucentWater,
                                               SurfaceChunkContinuousGrid& continuousGridOut,
                                               TranslucentWaterChunkGrid& waterGrid,
                                               bool& initializedWaterGrid) noexcept {
    continuousGridOut.spacingMeters =
        base.chunk.z / static_cast<float>(engine::surfaceExplorer::cellsPerSurfaceChunkSide);
    const bool useFastMagmaCorners =
        !separateTranslucentWater && localFlow.fluidKind == engine::surfaceExplorer::SurfaceFlowFluidKind::Magma &&
        !localFlow.useUniformAmbientShaderCooling && localFlow.ambientSkinSolidusKelvin > 0.0 &&
        localFlow.ambientSkinLiquidusKelvin > localFlow.ambientSkinSolidusKelvin &&
        base.cornerMagmaVoronoiHits.size() == base.cornerTemplates.size();
    for (std::size_t paddedRow = 0U; paddedRow < heightfieldPaddedVerticesPerSide; ++paddedRow) {
        for (std::size_t paddedColumn = 0U; paddedColumn < heightfieldPaddedVerticesPerSide; ++paddedColumn) {
            const std::size_t cornerIndex = paddedRow * heightfieldPaddedVerticesPerSide + paddedColumn;
            if (useFastMagmaCorners && base.cornerMagmaVoronoiHits[cornerIndex].validScaleMask != 0U) {
                continuousGridOut.cornerElevationsMeters[cornerIndex] = evaluateFastDynamicMagmaCornerElevationMeters(
                    localFlow, base.cornerTemplates[cornerIndex], base.cornerMagmaVoronoiHits[cornerIndex]);
                continue;
            }
            const engine::surfaceExplorer::ScopedMagmaCrustVoronoiCache voronoiScope(
                cornerIndex < base.cornerMagmaVoronoiHits.size() ? &base.cornerMagmaVoronoiHits[cornerIndex] : nullptr);
            if (!separateTranslucentWater) {
                continuousGridOut.cornerElevationsMeters[cornerIndex] =
                    evaluateDynamicFlowCornerElevationMeters(localFlow, base.cornerTemplates[cornerIndex]);
                continue;
            }
            const bool interiorVertex = paddedRow >= 1U && paddedRow <= heightfieldVerticesPerSide &&
                                        paddedColumn >= 1U && paddedColumn <= heightfieldVerticesPerSide;
            TranslucentWaterSample cornerWaterSample{};
            const float rawElevationMeters = evaluateDynamicFlowCornerElevationMeters(
                localFlow, base.cornerTemplates[cornerIndex], &cornerWaterSample, interiorVertex);
            recordTranslucentWaterSampleIfPresent(waterGrid, initializedWaterGrid, paddedRow, paddedColumn,
                                                  cornerWaterSample);
            continuousGridOut.cornerElevationsMeters[cornerIndex] =
                static_cast<float>(resolveMixedChunkOpaqueCornerElevationMeters(static_cast<double>(rawElevationMeters),
                                                                                cornerWaterSample));
        }
    }
}

inline void evaluateDynamicHeightfieldInteriorVertex(
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow, const DynamicFlowCellTemplate& vertexTemplate,
    bool separateTranslucentWater, std::size_t paddedRow, std::size_t paddedColumn, std::size_t paddedIndex,
    PackedAlbedoCache& albedoCache, TranslucentWaterChunkGrid& waterGrid, bool& initializedWaterGrid,
    std::array<float, continuousHeightfieldPaddedElevationCount + 3U>& primaryElevations,
    std::array<float, continuousHeightfieldVertexCount + 3U>& primaryTemperatures,
    std::array<float, continuousHeightfieldVertexCount + 3U>& primaryAlbedos) noexcept {
    const std::size_t vertexIndex =
        static_cast<std::size_t>(static_cast<int>(paddedRow) - 1) * heightfieldVerticesPerSide +
        static_cast<std::size_t>(static_cast<int>(paddedColumn) - 1);
    const float baseLiquidWaterFraction =
        separateTranslucentWater
            ? 0.0f
            : computeOceanDecompositionLiquidWaterFraction(vertexTemplate.oceanSurfaceDecomposition);
    const bool baseContinuousWaterMesh = !separateTranslucentWater && computeOceanDecompositionContinuousWaterMeshFlag(
                                                                          vertexTemplate.oceanSurfaceDecomposition);
    if (!separateTranslucentWater && vertexTemplate.southWestIndex == invalidLocalFlowCellIndex) {
        primaryElevations[paddedIndex] = static_cast<float>(vertexTemplate.baseElevationMeters);
        primaryTemperatures[vertexIndex] = packSurfaceTemperatureAndAttributesToSafeFloat(
            vertexTemplate.baseTemperatureKelvin, vertexTemplate.baseOpticalProperties);
        primaryAlbedos[vertexIndex] =
            albedoCache.pack(vertexTemplate.baseMatteAlbedoRgb, baseLiquidWaterFraction, baseContinuousWaterMesh,
                             vertexTemplate.baseOpticalProperties.snowIceCover);
        return;
    }
    double continuousElevationMeters = vertexTemplate.baseElevationMeters;
    const SampledSurfaceCell baseCell{
        .surfaceTemperatureKelvin = vertexTemplate.baseTemperatureKelvin,
        .matteAlbedoRgb = vertexTemplate.baseMatteAlbedoRgb,
        .packedMatteAlbedo =
            albedoCache.pack(vertexTemplate.baseMatteAlbedoRgb, baseLiquidWaterFraction, baseContinuousWaterMesh,
                             vertexTemplate.baseOpticalProperties.snowIceCover),
        .opticalProperties = vertexTemplate.baseOpticalProperties,
    };
    TranslucentWaterSample vertexWaterSample{};
    const SampledSurfaceCell evaluated =
        evaluateDynamicFlowCell(localFlow, vertexTemplate, baseCell, albedoCache, &continuousElevationMeters,
                                separateTranslucentWater ? &vertexWaterSample : nullptr);
    if (separateTranslucentWater) {
        recordTranslucentWaterSampleIfPresent(waterGrid, initializedWaterGrid, paddedRow, paddedColumn,
                                              vertexWaterSample);
    }
    if (separateTranslucentWater && vertexWaterSample.hasWater) {
        double opaqueElevationMeters = continuousElevationMeters;
        const SampledSurfaceCell opaqueCell = resolveOpaquePassSolidCellForTranslucentWater(
            evaluated, continuousElevationMeters, vertexWaterSample, false, &opaqueElevationMeters);
        primaryElevations[paddedIndex] = static_cast<float>(opaqueElevationMeters);
        primaryTemperatures[vertexIndex] = packSampledCellTemperatureWord(opaqueCell);
        primaryAlbedos[vertexIndex] = opaqueCell.packedMatteAlbedo;
    } else {
        primaryElevations[paddedIndex] = static_cast<float>(continuousElevationMeters);
        primaryTemperatures[vertexIndex] = packSampledCellTemperatureWord(evaluated);
        primaryAlbedos[vertexIndex] = resolveSampledCellPackedAlbedo(evaluated);
    }
}

inline void appendDynamicChunkHeightfieldSeamSkirts(std::vector<glm::vec4>& wallWords, glm::vec4 chunk,
                                                    unsigned edgeFlags, const SampledChunkCells& cells,
                                                    const engine::surfaceExplorer::SurfaceRelief& relief,
                                                    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary,
                                                    const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                    double radiusMeters,
                                                    const SurfaceChunkContinuousGrid& continuousGrid) {
    std::uint32_t hintTriangleIndex = engine::surfaceExplorer::invalidDelaunayTriangleHint;
    for (const auto& descriptor : surfaceBorderSideDescriptors) {
        if (surfaceBorderSideIsOwned(edgeFlags, descriptor.sideBit) && (edgeFlags & descriptor.sideBit) != 0U) {
            appendHeightfieldSeamSkirt(wallWords, chunk, descriptor, &cells, nullptr, relief, planetary, explorer,
                                       radiusMeters, true, hintTriangleIndex, &continuousGrid);
        }
    }
}

} // namespace derivean::render::world
