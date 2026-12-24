#pragma once

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "surface-chunk-cache/fn/AppendWaterHeightfieldSeamSkirt.hpp"
#include "surface-chunk-cache/fn/BakeContinuousHeightfieldChunk.hpp"
#include "surface-chunk-cache/fn/BakeSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/fn/BuildTranslucentWaterChunkOverlay.hpp"
#include "surface-chunk-cache/fn/BuildVoxelWaterChunkGeometry.hpp"
#include "surface-chunk-cache/fn/SampleDynamicFlowCellInternal.hpp"
#include "surface-chunk-cache/schema/CachedDynamicChunkBase.hpp"
#include "surface-relief/fn/CompositeWaterFlowSeaIceOverlay.hpp"
#include "surface-relief/fn/EvaluateMagmaCrustVoronoi.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <utility>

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
    const double radiusMeters = localFlow.planetRadiusMeters;
    const std::uint64_t seed = localFlow.worldCrustSeed;
    baseInOut.interiorMagmaVoronoiHits.resize(baseInOut.interiorTemplates.size());
    for (std::size_t index = 0U; index < baseInOut.interiorTemplates.size(); ++index) {
        baseInOut.interiorMagmaVoronoiHits[index] = engine::surfaceExplorer::precomputeMagmaCrustVoronoiHits(
            baseInOut.interiorTemplates[index].surfaceDirectionUnit, radiusMeters, seed, 0.25);
    }
    baseInOut.cornerMagmaVoronoiHits.resize(baseInOut.cornerTemplates.size());
    for (std::size_t index = 0U; index < baseInOut.cornerTemplates.size(); ++index) {
        baseInOut.cornerMagmaVoronoiHits[index] = engine::surfaceExplorer::precomputeMagmaCrustVoronoiHits(
            baseInOut.cornerTemplates[index].surfaceDirectionUnit, radiusMeters, seed, 0.25);
    }
    baseInOut.borderMagmaVoronoiHits.resize(baseInOut.borderTemplates.size());
    for (std::size_t index = 0U; index < baseInOut.borderTemplates.size(); ++index) {
        baseInOut.borderMagmaVoronoiHits[index] = engine::surfaceExplorer::precomputeMagmaCrustVoronoiHits(
            baseInOut.borderTemplates[index].flowTemplate.surfaceDirectionUnit, radiusMeters, seed, 0.25);
    }
}

[[nodiscard]] inline SampledSurfaceCell resolveStaticWaterOpaqueCellFromBase(
    const SampledSurfaceCell& baseCell, const DynamicFlowCellTemplate& flowTemplate) noexcept {
    if (flowTemplate.oceanSurfaceDecomposition.hasWater) {
        const TranslucentWaterSample staticWater = makeTranslucentWaterSampleFromDecomposition(
            flowTemplate.oceanSurfaceDecomposition, flowTemplate.baseElevationMeters,
            flowTemplate.baseTemperatureKelvin, flowTemplate.baseMatteAlbedoRgb);
        return resolveOpaquePassSolidCellForTranslucentWater(baseCell, flowTemplate.baseElevationMeters, staticWater,
                                                             false);
    }
    SampledSurfaceCell solidCell = baseCell;
    solidCell.packedMatteAlbedo = packSurfaceMatteAlbedoToSafeFloat(solidCell.matteAlbedoRgb, 0.0f, false);
    return solidCell;
}

inline void buildStaticWaterVoxelOpaquePassIfEligible(
    CachedDynamicChunkBase& baseInOut, const engine::surfaceExplorer::SurfaceRelief& relief,
    const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary,
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters, std::uint32_t& hintTriangleIndex) {
    baseInOut.staticWaterVoxelOpaquePass.reset();
    if (localFlow.fluidKind != engine::surfaceExplorer::SurfaceFlowFluidKind::Water ||
        baseInOut.chunk.z > maximumTranslucentWaterChunkMeters || baseInOut.isContinuousHeightfield) {
        return;
    }
    const auto templateHasSeaIce = [](const DynamicFlowCellTemplate& cellTemplate) noexcept -> bool {
        const auto& ocean = cellTemplate.oceanSurfaceDecomposition;
        return ocean.hasWater && (ocean.seaIceConcentrationFraction > 1.0e-4f || ocean.seaIceBlendWeight > 1.0e-4f);
    };
    for (const auto& cellTemplate : baseInOut.interiorTemplates) {
        if (templateHasSeaIce(cellTemplate)) {
            return;
        }
    }
    for (const auto& cornerTemplate : baseInOut.cornerTemplates) {
        if (templateHasSeaIce(cornerTemplate)) {
            return;
        }
    }
    for (const auto& borderEntry : baseInOut.borderTemplates) {
        if (templateHasSeaIce(borderEntry.flowTemplate)) {
            return;
        }
    }
    const auto edgeFlags = static_cast<unsigned>(baseInOut.chunk.w);
    const bool bordersContinuousHeightfield =
        planetary != nullptr && baseInOut.chunk.z * 2.0f >= continuousHeightfieldMinimumChunkMeters;
    if (bordersContinuousHeightfield && planetary->hasAuthoritativeSeaIce) {
        for (const auto& descriptor : surfaceBorderSideDescriptors) {
            if (surfaceBorderSideIsOwned(edgeFlags, descriptor.sideBit) && (edgeFlags & descriptor.sideBit) != 0U &&
                neighborChunkMayContainFloatingSeaIce(baseInOut.chunk, descriptor, true, *planetary, explorer,
                                                      radiusMeters, hintTriangleIndex)) {
                return;
            }
        }
    }

    auto staticPass = std::make_shared<CachedDynamicWaterVoxelOpaquePass>();
    for (std::size_t cellIndex = 0U; cellIndex < baseInOut.baseCells.size(); ++cellIndex) {
        staticPass->opaqueSolidCells[cellIndex] = resolveStaticWaterOpaqueCellFromBase(
            baseInOut.baseCells[cellIndex], baseInOut.interiorTemplates[cellIndex]);
    }
    std::size_t borderCursor = 0U;
    staticPass->opaqueBorderLines = populateOwnedSurfaceBorderLines(
        edgeFlags, bordersContinuousHeightfield, [&](const SurfaceBorderSideDescriptor&, int, int) {
            const auto& borderEntry = baseInOut.borderTemplates[borderCursor++];
            return resolveStaticWaterOpaqueCellFromBase(borderEntry.baseCell, borderEntry.flowTemplate);
        });
    staticPass->opaqueContinuousGrid.spacingMeters =
        baseInOut.chunk.z / static_cast<float>(engine::surfaceExplorer::cellsPerSurfaceChunkSide);
    for (std::size_t cornerIndex = 0U; cornerIndex < baseInOut.cornerTemplates.size(); ++cornerIndex) {
        const auto& cornerTemplate = baseInOut.cornerTemplates[cornerIndex];
        const auto& ocean = cornerTemplate.oceanSurfaceDecomposition;
        const double opaqueElevationMeters =
            ocean.hasWater ? computeClampedOpaqueSeabedElevationMeters(ocean.solidBedElevationMeters,
                                                                       ocean.waterSurfaceReferenceElevationMeters,
                                                                       ocean.waterSurfaceReferenceElevationMeters)
                           : cornerTemplate.baseElevationMeters;
        staticPass->opaqueContinuousGrid.cornerElevationsMeters[cornerIndex] =
            static_cast<float>(opaqueElevationMeters);
    }

    CachedSurfaceChunkGeometry bakedOpaque{};
    bakeSampledSurfaceChunk(bakedOpaque, baseInOut.chunk, staticPass->opaqueSolidCells, staticPass->opaqueBorderLines,
                            radiusMeters, {}, &staticPass->opaqueContinuousGrid);
    if (bordersContinuousHeightfield) {
        for (const auto& descriptor : surfaceBorderSideDescriptors) {
            if (surfaceBorderSideIsOwned(edgeFlags, descriptor.sideBit) && (edgeFlags & descriptor.sideBit) != 0U) {
                appendHeightfieldSeamSkirt(bakedOpaque.wallWords, baseInOut.chunk, descriptor,
                                           &staticPass->opaqueSolidCells, nullptr, relief, *planetary, explorer,
                                           radiusMeters, true, hintTriangleIndex, &staticPass->opaqueContinuousGrid);
            }
        }
    }
    staticPass->roofKind = bakedOpaque.roofKind;
    staticPass->uniformRoofWords = bakedOpaque.uniformRoofWords;
    staticPass->mixedRoofWords = std::move(bakedOpaque.mixedRoofWords);
    staticPass->gapWords = std::move(bakedOpaque.gapWords);
    staticPass->wallWords = std::move(bakedOpaque.wallWords);
    staticPass->valid = true;
    baseInOut.staticWaterVoxelOpaquePass = std::move(staticPass);
}

inline void buildStaticWaterHeightfieldOpaquePassIfEligible(
    CachedDynamicChunkBase& baseInOut, glm::vec4 chunk,
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary,
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters, std::uint32_t& hintTriangleIndex) {
    baseInOut.staticWaterHeightfieldOpaquePass.reset();
    if (localFlow.fluidKind != engine::surfaceExplorer::SurfaceFlowFluidKind::Water ||
        chunk.z > maximumTranslucentWaterChunkMeters || baseInOut.continuousHeightfieldTemplates.empty()) {
        return;
    }
    std::array<bool, 4U> sideBordersCombinedSeaIce{};
    if (scanHeightfieldTemplatesForFloatingSeaIce(baseInOut.continuousHeightfieldTemplates,
                                                  sideBordersCombinedSeaIce)) {
        return;
    }
    detectNeighborChunkSeaIceBorders(chunk, &planetary, &explorer, radiusMeters, hintTriangleIndex,
                                     sideBordersCombinedSeaIce);

    auto staticPass = std::make_shared<CachedDynamicWaterHeightfieldOpaquePass>();
    staticPass->sideBordersCombinedSeaIce = sideBordersCombinedSeaIce;
    for (std::size_t paddedRow = 0U; paddedRow < heightfieldPaddedVerticesPerSide; ++paddedRow) {
        const int gridRow = static_cast<int>(paddedRow) - 1;
        const bool interiorRow =
            gridRow >= 0 && gridRow <= static_cast<int>(engine::surfaceExplorer::cellsPerSurfaceChunkSide);
        for (std::size_t paddedColumn = 0U; paddedColumn < heightfieldPaddedVerticesPerSide; ++paddedColumn) {
            const int gridColumn = static_cast<int>(paddedColumn) - 1;
            const bool interiorColumn =
                gridColumn >= 0 && gridColumn <= static_cast<int>(engine::surfaceExplorer::cellsPerSurfaceChunkSide);
            const std::size_t paddedIndex = paddedRow * heightfieldPaddedVerticesPerSide + paddedColumn;
            const DynamicFlowCellTemplate& vertexTemplate = baseInOut.continuousHeightfieldTemplates[paddedIndex];
            const auto& ocean = vertexTemplate.oceanSurfaceDecomposition;
            if (ocean.hasWater) {
                const TranslucentWaterSample staticWater = makeTranslucentWaterSampleFromDecomposition(
                    ocean, vertexTemplate.baseElevationMeters, vertexTemplate.baseTemperatureKelvin,
                    vertexTemplate.baseMatteAlbedoRgb);
                double opaqueElevationMeters = vertexTemplate.baseElevationMeters;
                const SampledSurfaceCell baseCell{
                    .surfaceTemperatureKelvin = vertexTemplate.baseTemperatureKelvin,
                    .matteAlbedoRgb = vertexTemplate.baseMatteAlbedoRgb,
                };
                const SampledSurfaceCell opaqueCell = resolveOpaquePassSolidCellForTranslucentWater(
                    baseCell, vertexTemplate.baseElevationMeters, staticWater, false, &opaqueElevationMeters);
                staticPass->seabedElevations[paddedIndex] = static_cast<float>(opaqueElevationMeters);
                if (interiorRow && interiorColumn) {
                    const std::size_t vertexIndex = static_cast<std::size_t>(gridRow) * heightfieldVerticesPerSide +
                                                    static_cast<std::size_t>(gridColumn);
                    staticPass->seabedTemperatures[vertexIndex] = opaqueCell.surfaceTemperatureKelvin;
                    staticPass->seabedAlbedos[vertexIndex] = opaqueCell.packedMatteAlbedo;
                }
            } else {
                staticPass->seabedElevations[paddedIndex] = static_cast<float>(vertexTemplate.baseElevationMeters);
                if (interiorRow && interiorColumn) {
                    const std::size_t vertexIndex = static_cast<std::size_t>(gridRow) * heightfieldVerticesPerSide +
                                                    static_cast<std::size_t>(gridColumn);
                    staticPass->seabedTemperatures[vertexIndex] = vertexTemplate.baseTemperatureKelvin;
                    staticPass->seabedAlbedos[vertexIndex] =
                        packSurfaceMatteAlbedoToSafeFloat(vertexTemplate.baseMatteAlbedoRgb, 0.0f, false);
                }
            }
        }
    }
    CachedSurfaceChunkGeometry temporaryRoof{};
    commitContinuousHeightfieldRoofWords(temporaryRoof, chunk, staticPass->seabedElevations,
                                         staticPass->seabedTemperatures, staticPass->seabedAlbedos);
    staticPass->heightfieldRoofWords = std::move(temporaryRoof.heightfieldRoofWords);
    staticPass->valid = true;
    baseInOut.staticWaterHeightfieldOpaquePass = std::move(staticPass);
}

} // namespace derivean::render::world
