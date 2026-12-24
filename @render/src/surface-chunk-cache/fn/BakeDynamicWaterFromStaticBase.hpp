#pragma once

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "surface-chunk-cache/fn/AppendWaterHeightfieldSeamSkirt.hpp"
#include "surface-chunk-cache/fn/BakeContinuousHeightfieldChunk.hpp"
#include "surface-chunk-cache/fn/BakeSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/fn/BuildTranslucentWaterChunkOverlay.hpp"
#include "surface-chunk-cache/fn/BuildVoxelWaterChunkGeometry.hpp"
#include "surface-chunk-cache/fn/PatchDynamicWaterShoreWetting.hpp"
#include "surface-chunk-cache/fn/SampleDynamicFlowCellInternal.hpp"
#include "surface-chunk-cache/schema/CachedDynamicChunkBase.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"

#include <cstddef>

namespace derivean::render::world {

inline void recordTranslucentWaterSampleIfPresent(TranslucentWaterChunkGrid& waterGrid, bool& initializedWaterGrid,
                                                  std::size_t paddedRow, std::size_t paddedColumn,
                                                  const TranslucentWaterSample& sample) noexcept {
    if (sample.hasWater || sample.hasNearbyWaterSurface) {
        if (!initializedWaterGrid) {
            waterGrid = {};
            initializedWaterGrid = true;
        }
        recordTranslucentWaterGridSample(waterGrid, paddedRow, paddedColumn, sample);
    }
}

inline void bakeDynamicWaterVoxelFromStaticBase(CachedSurfaceChunkGeometry& output, const CachedDynamicChunkBase& base,
                                                const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary,
                                                const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow,
                                                double radiusMeters, bool omitCachedStaticOpaquePass = false) {
    constexpr int cellsPerSide = static_cast<int>(engine::surfaceExplorer::cellsPerSurfaceChunkSide);
    constexpr std::size_t sideCells = engine::surfaceExplorer::cellsPerSurfaceChunkSide;
    const auto& staticPass = *base.staticWaterVoxelOpaquePass;
    output.heightfieldRoofWords.clear();
    output.waterSurfaceWords.clear();
    output.waterVoxelRoofWords.clear();
    output.waterWallWords.clear();
    output.waterSurfaceHasDryShorelineVertex = false;

    thread_local TranslucentWaterChunkGrid waterGrid{};
    thread_local VoxelWaterChunkSamples voxelWaterSamples{};
    thread_local SampledChunkCells patchedOpaqueCells{};
    voxelWaterSamples.anyWaterSample = false;
    bool initializedWaterGrid = false;
    bool anyShoreCellWetted = false;
    for (std::size_t cellIndex = 0U; cellIndex < staticPass.opaqueSolidCells.size(); ++cellIndex) {
        const EvaluatedDynamicIceFreeWaterSample evaluatedWater =
            evaluateDynamicIceFreeWaterSampleOnly(localFlow, base.interiorTemplates[cellIndex], false, false);
        recordVoxelWaterInteriorCellSample(voxelWaterSamples, waterGrid, initializedWaterGrid, cellIndex,
                                           cellIndex / sideCells, cellIndex % sideCells, evaluatedWater.waterSample);
        if (!base.interiorTemplates[cellIndex].oceanSurfaceDecomposition.hasWater &&
            (evaluatedWater.waterSample.hasWater || evaluatedWater.effectiveBlendWeight > 0.0)) {
            SampledSurfaceCell wettedCell{};
            if (evaluateDynamicShoreWettedOpaqueCell(base.interiorTemplates[cellIndex],
                                                     staticPass.opaqueSolidCells[cellIndex], evaluatedWater,
                                                     wettedCell)) {
                if (!anyShoreCellWetted) {
                    patchedOpaqueCells = staticPass.opaqueSolidCells;
                    anyShoreCellWetted = true;
                }
                patchedOpaqueCells[cellIndex] = wettedCell;
            }
        }
    }

    if (anyShoreCellWetted) {
        output.omitOpaqueRoofPass = false;
        writePatchedDynamicShoreVoxelOpaquePass(output, base.chunk, staticPass, patchedOpaqueCells);
    } else if (omitCachedStaticOpaquePass) {
        output.roofKind = SurfaceChunkRoofKind::Uniform;
        output.omitOpaqueRoofPass = true;
        output.mixedRoofWords.clear();
        output.gapWords.clear();
        output.wallWords.clear();
    } else {
        output.omitOpaqueRoofPass = false;
        output.roofKind = staticPass.opaqueGeometry.roofKind;
        output.uniformRoofWords = staticPass.opaqueGeometry.uniformRoofWords;
        output.mixedRoofWords = staticPass.opaqueGeometry.mixedRoofWords;
        output.gapWords = staticPass.opaqueGeometry.gapWords;
        output.wallWords = staticPass.opaqueGeometry.wallWords;
    }

    const auto edgeFlags = static_cast<unsigned>(base.chunk.w);
    const bool bordersContinuousHeightfield =
        planetary != nullptr && base.chunk.z * 2.0f >= continuousHeightfieldMinimumChunkMeters;
    std::size_t borderCursor = 0U;
    for (const auto& descriptor : surfaceBorderSideDescriptors) {
        const bool coarseNeighbor = (edgeFlags & descriptor.sideBit) != 0U;
        if (!surfaceBorderSideIsOwned(edgeFlags, descriptor.sideBit) ||
            (coarseNeighbor && bordersContinuousHeightfield)) {
            continue;
        }
        const int width = coarseNeighbor ? 2 : 1;
        for (int offset = 0; offset < cellsPerSide; offset += width) {
            const auto& borderTemplate = base.borderTemplates[borderCursor++];
            if (width == 1) {
                const EvaluatedDynamicIceFreeWaterSample borderWater =
                    evaluateDynamicIceFreeWaterSampleOnly(localFlow, borderTemplate.flowTemplate, false, false);
                recordVoxelWaterBorderCellSample(voxelWaterSamples, descriptor.sideBit, offset, width,
                                                 borderWater.waterSample);
            }
        }
    }

    for (std::size_t paddedRow = 0U; paddedRow < heightfieldPaddedVerticesPerSide; ++paddedRow) {
        for (std::size_t paddedColumn = 0U; paddedColumn < heightfieldPaddedVerticesPerSide; ++paddedColumn) {
            const std::size_t cornerIndex = paddedRow * heightfieldPaddedVerticesPerSide + paddedColumn;
            const bool interiorVertex = paddedRow >= 1U && paddedRow <= heightfieldVerticesPerSide &&
                                        paddedColumn >= 1U && paddedColumn <= heightfieldVerticesPerSide;
            const EvaluatedDynamicIceFreeWaterSample cornerWater = evaluateDynamicIceFreeWaterSampleOnly(
                localFlow, base.cornerTemplates[cornerIndex], true, interiorVertex);
            recordTranslucentWaterSampleIfPresent(waterGrid, initializedWaterGrid, paddedRow, paddedColumn,
                                                  cornerWater.waterSample);
        }
    }

    if (initializedWaterGrid || voxelWaterSamples.anyWaterSample) {
        if (!initializedWaterGrid) {
            waterGrid = {};
        } else if (voxelWaterSamples.anyWaterSample) {
            hydrateVoxelWaterSamplesFromCornerGrid(voxelWaterSamples, staticPass.opaqueBorderLines, waterGrid);
        }
        bakeVoxelWaterChunkGeometry(output.waterVoxelRoofWords, output.waterWallWords, base.chunk,
                                    staticPass.opaqueSolidCells, staticPass.opaqueBorderLines, voxelWaterSamples,
                                    staticPass.opaqueContinuousGrid, waterGrid, radiusMeters);
    }
    updateEstimatedSurfaceChunkBytes(output);
}

inline void bakeDynamicWaterHeightfieldFromStaticBase(
    CachedSurfaceChunkGeometry& output, const CachedDynamicChunkBase& base,
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow, bool omitCachedStaticOpaquePass = false) {
    constexpr int cellsPerSide = static_cast<int>(engine::surfaceExplorer::cellsPerSurfaceChunkSide);
    const auto& staticPass = *base.staticWaterHeightfieldOpaquePass;
    thread_local TranslucentWaterChunkGrid waterGrid{};
    thread_local std::array<float, continuousHeightfieldVertexCount + 3U> patchedTemperatures{};
    thread_local std::array<float, continuousHeightfieldVertexCount + 3U> patchedAlbedos{};
    bool initializedWaterGrid = false;
    bool anyShoreVertexWetted = false;
    for (std::size_t paddedRow = 0U; paddedRow < heightfieldPaddedVerticesPerSide; ++paddedRow) {
        const int gridRow = static_cast<int>(paddedRow) - 1;
        const bool interiorRow = gridRow >= 0 && gridRow <= cellsPerSide;
        for (std::size_t paddedColumn = 0U; paddedColumn < heightfieldPaddedVerticesPerSide; ++paddedColumn) {
            const int gridColumn = static_cast<int>(paddedColumn) - 1;
            const bool interiorColumn = gridColumn >= 0 && gridColumn <= cellsPerSide;
            const std::size_t paddedIndex = paddedRow * heightfieldPaddedVerticesPerSide + paddedColumn;
            const DynamicFlowCellTemplate& vertexTemplate = base.continuousHeightfieldTemplates[paddedIndex];
            const EvaluatedDynamicIceFreeWaterSample evaluatedWater =
                evaluateDynamicIceFreeWaterSampleOnly(localFlow, vertexTemplate, true, interiorRow && interiorColumn);
            recordTranslucentWaterSampleIfPresent(waterGrid, initializedWaterGrid, paddedRow, paddedColumn,
                                                  evaluatedWater.waterSample);
            if (interiorRow && interiorColumn && !vertexTemplate.oceanSurfaceDecomposition.hasWater &&
                (evaluatedWater.waterSample.hasWater || evaluatedWater.effectiveBlendWeight > 0.0)) {
                const std::size_t vertexIndex = static_cast<std::size_t>(gridRow) * heightfieldVerticesPerSide +
                                                static_cast<std::size_t>(gridColumn);
                const SampledSurfaceCell baseCell{
                    .surfaceTemperatureKelvin = vertexTemplate.baseTemperatureKelvin,
                    .matteAlbedoRgb = vertexTemplate.baseMatteAlbedoRgb,
                    .packedMatteAlbedo = staticPass.seabedAlbedos[vertexIndex],
                    .opticalProperties = vertexTemplate.baseOpticalProperties,
                };
                SampledSurfaceCell wettedCell{};
                if (evaluateDynamicShoreWettedOpaqueCell(vertexTemplate, baseCell, evaluatedWater, wettedCell)) {
                    if (!anyShoreVertexWetted) {
                        patchedTemperatures = staticPass.seabedTemperatures;
                        patchedAlbedos = staticPass.seabedAlbedos;
                        anyShoreVertexWetted = true;
                    }
                    patchedTemperatures[vertexIndex] = packSampledCellTemperatureWord(wettedCell);
                    patchedAlbedos[vertexIndex] = wettedCell.packedMatteAlbedo;
                }
            }
        }
    }

    if (anyShoreVertexWetted) {
        output.omitOpaqueRoofPass = false;
        output.roofKind = SurfaceChunkRoofKind::Heightfield;
        commitContinuousHeightfieldRoofWords(output, base.chunk, staticPass.seabedElevations, patchedTemperatures,
                                             patchedAlbedos);
    } else if (omitCachedStaticOpaquePass) {
        output.roofKind = SurfaceChunkRoofKind::Uniform;
        output.omitOpaqueRoofPass = true;
        output.heightfieldRoofWords.clear();
    } else {
        output.omitOpaqueRoofPass = false;
        output.roofKind = SurfaceChunkRoofKind::Heightfield;
        output.heightfieldRoofWords = staticPass.opaqueGeometry.heightfieldRoofWords;
        if (!output.heightfieldRoofWords.empty()) {
            output.heightfieldRoofWords[0U].w = base.chunk.w;
        }
    }

    if (initializedWaterGrid) {
        bakeWaterSurfaceChunkWords(output.waterSurfaceWords, base.chunk, waterGrid,
                                   &output.waterSurfaceHasDryShorelineVertex);
        appendWaterHeightfieldClosureSkirts(output.wallWords, base.chunk, staticPass.seabedElevations,
                                            anyShoreVertexWetted ? patchedTemperatures : staticPass.seabedTemperatures,
                                            anyShoreVertexWetted ? patchedAlbedos : staticPass.seabedAlbedos, waterGrid,
                                            staticPass.sideBordersCombinedSeaIce);
    }
    updateEstimatedSurfaceChunkBytes(output);
}

} // namespace derivean::render::world
