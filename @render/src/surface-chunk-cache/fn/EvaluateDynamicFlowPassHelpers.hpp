#pragma once

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "regional-surface-geometry/fn/PackSurfaceTemperatureAndAttributes.hpp"
#include "surface-chunk-cache/fn/BakeContinuousHeightfieldChunk.hpp"
#include "surface-chunk-cache/fn/BakeDynamicWaterFromStaticBase.hpp"
#include "surface-chunk-cache/fn/BuildTranslucentWaterChunkOverlay.hpp"
#include "surface-chunk-cache/fn/SampleDynamicFlowCell.hpp"
#include "surface-chunk-cache/schema/DynamicFlowCellTemplate.hpp"
#include "surface-chunk-cache/schema/TranslucentWaterChunkGrid.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"

#include <array>
#include <cstddef>

namespace derivean::render::world {

inline void evaluateDynamicHeightfieldInteriorVertex(
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow, const DynamicFlowCellTemplate& vertexTemplate,
    bool separateTranslucentWater, std::size_t paddedRow, std::size_t paddedColumn, std::size_t paddedIndex,
    PackedAlbedoCache& albedoCache, TranslucentWaterChunkGrid& waterGrid, bool& initializedWaterGrid,
    std::array<float, continuousHeightfieldPaddedElevationCount + 3U>& primaryElevations,
    std::array<float, continuousHeightfieldVertexCount + 3U>& primaryTemperatures,
    std::array<float, continuousHeightfieldVertexCount + 3U>& primaryAlbedos,
    glm::vec4 patchToChartVelocityBasis = {1.0f, 0.0f, 0.0f, 1.0f}) noexcept {
    const std::size_t vertexIndex =
        static_cast<std::size_t>(static_cast<int>(paddedRow) - 1) * heightfieldVerticesPerSide +
        static_cast<std::size_t>(static_cast<int>(paddedColumn) - 1);
    const float baseLiquidWaterFraction =
        separateTranslucentWater
            ? 0.0f
            : computeOceanDecompositionLiquidWaterFraction(vertexTemplate.oceanSurfaceDecomposition);
    if (!separateTranslucentWater && vertexTemplate.southWestIndex == invalidLocalFlowCellIndex) {
        primaryElevations[paddedIndex] = static_cast<float>(vertexTemplate.baseElevationMeters);
        primaryTemperatures[vertexIndex] = packSurfaceTemperatureAndAttributesToSafeFloat(
            vertexTemplate.baseTemperatureKelvin, vertexTemplate.baseOpticalProperties);
        primaryAlbedos[vertexIndex] = albedoCache.pack(vertexTemplate.baseMatteAlbedoRgb, baseLiquidWaterFraction,
                                                       vertexTemplate.baseOpticalProperties.snowIceCover);
        return;
    }
    double continuousElevationMeters = vertexTemplate.baseElevationMeters;
    const SampledSurfaceCell baseCell{
        .surfaceTemperatureKelvin = vertexTemplate.baseTemperatureKelvin,
        .matteAlbedoRgb = vertexTemplate.baseMatteAlbedoRgb,
        .packedMatteAlbedo = albedoCache.pack(vertexTemplate.baseMatteAlbedoRgb, baseLiquidWaterFraction,
                                              vertexTemplate.baseOpticalProperties.snowIceCover),
        .opticalProperties = vertexTemplate.baseOpticalProperties,
    };
    TranslucentWaterSample vertexWaterSample{};
    const SampledSurfaceCell evaluated = evaluateDynamicFlowCell(
        localFlow, vertexTemplate, baseCell, albedoCache, &continuousElevationMeters,
        separateTranslucentWater ? &vertexWaterSample : nullptr, false, patchToChartVelocityBasis);
    if (separateTranslucentWater) {
        recordTranslucentWaterSampleIfPresent(waterGrid, initializedWaterGrid, paddedRow, paddedColumn,
                                              vertexWaterSample);
        double opaqueElevationMeters = continuousElevationMeters;
        const SampledSurfaceCell opaqueCell = resolveOpaquePassSolidCellForTranslucentWater(
            evaluated, continuousElevationMeters, vertexWaterSample, &opaqueElevationMeters);
        primaryElevations[paddedIndex] = static_cast<float>(opaqueElevationMeters);
        primaryTemperatures[vertexIndex] = packSampledCellTemperatureWord(opaqueCell);
        primaryAlbedos[vertexIndex] = opaqueCell.packedMatteAlbedo;
    } else {
        primaryElevations[paddedIndex] = static_cast<float>(continuousElevationMeters);
        primaryTemperatures[vertexIndex] = packSampledCellTemperatureWord(evaluated);
        primaryAlbedos[vertexIndex] = resolveSampledCellPackedAlbedo(evaluated);
    }
}

} // namespace derivean::render::world
