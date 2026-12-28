#pragma once

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "surface-chunk-cache/fn/BakeContinuousHeightfieldChunk.hpp"
#include "surface-chunk-cache/fn/BakeSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/fn/BuildTranslucentWaterChunkOverlay.hpp"
#include "surface-chunk-cache/fn/PatchDynamicWaterShoreWetting.hpp"
#include "surface-chunk-cache/schema/CachedDynamicChunkBase.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"

#include <array>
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

inline void bakeDynamicWaterHeightfieldFromStaticBase(
    CachedSurfaceChunkGeometry& output, const CachedDynamicChunkBase& base,
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow, bool omitCachedStaticOpaquePass = false) {
    constexpr int cellsPerSide = static_cast<int>(engine::surfaceExplorer::cellsPerSurfaceChunkSide);
    const auto& staticPass = *base.staticWaterHeightfieldOpaquePass;
    auto& waterGrid = acquireThreadLocalTranslucentWaterChunkGrid();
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
            const EvaluatedDynamicIceFreeWaterSample evaluatedWater = evaluateDynamicIceFreeWaterSampleOnly(
                localFlow, vertexTemplate, true, interiorRow && interiorColumn, base.patchToChartVelocityBasis);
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
                                             patchedAlbedos, base.geologicalStructureWord);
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
    }
    updateEstimatedSurfaceChunkBytes(output);
}

} // namespace derivean::render::world
