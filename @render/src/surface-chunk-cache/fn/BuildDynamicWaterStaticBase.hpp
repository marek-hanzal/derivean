#pragma once

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "regional-surface-geometry/fn/PackSurfaceChunkLayerCover.hpp"
#include "regional-surface-geometry/fn/PackSurfaceTemperatureAndAttributes.hpp"
#include "surface-chunk-cache/fn/BakeContinuousHeightfieldChunk.hpp"
#include "surface-chunk-cache/fn/BakeSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/fn/BuildTranslucentWaterChunkOverlay.hpp"
#include "surface-chunk-cache/fn/HashSurfaceChunkKeys.hpp"
#include "surface-chunk-cache/schema/CachedDynamicChunkBase.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <memory>
#include <utility>

namespace derivean::render::world {

inline constexpr double staticWaterShoreWettingClearanceMeters = 6.0;

[[nodiscard]] inline bool cellTemplateHasPotentialDynamicShoreWetting(
    const DynamicFlowCellTemplate& cellTemplate, const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow,
    double waveHeightMarginMeters) noexcept {
    const auto& ocean = cellTemplate.oceanSurfaceDecomposition;
    if (ocean.hasWater) {
        return false;
    }
    const double clearanceMeters = std::max(staticWaterShoreWettingClearanceMeters, waveHeightMarginMeters);
    const bool nearReferenceWater =
        ocean.hasNearbyWaterSurface &&
        cellTemplate.baseElevationMeters < ocean.waterSurfaceReferenceElevationMeters + clearanceMeters;
    const bool nearDynamicWater = localFlow.hasActiveMobileFlow && std::isfinite(localFlow.maximumElevationMeters) &&
                                  cellTemplate.baseElevationMeters < localFlow.maximumElevationMeters + clearanceMeters;
    return nearReferenceWater || nearDynamicWater;
}

[[nodiscard]] inline SampledSurfaceCell resolveStaticWaterOpaqueCellFromBase(
    const SampledSurfaceCell& baseCell, const DynamicFlowCellTemplate& flowTemplate,
    double* opaqueElevationMetersOut = nullptr) noexcept {
    if (flowTemplate.oceanSurfaceDecomposition.hasWater) {
        const TranslucentWaterSample staticWater = makeTranslucentWaterSampleFromDecomposition(
            flowTemplate.oceanSurfaceDecomposition, flowTemplate.baseElevationMeters,
            flowTemplate.baseTemperatureKelvin, flowTemplate.baseMatteAlbedoRgb);
        return resolveOpaquePassSolidCellForTranslucentWater(baseCell, flowTemplate.baseElevationMeters, staticWater,
                                                             opaqueElevationMetersOut);
    }
    if (opaqueElevationMetersOut != nullptr) {
        *opaqueElevationMetersOut = flowTemplate.baseElevationMeters;
    }
    SampledSurfaceCell solidCell = baseCell;
    solidCell.packedMatteAlbedo =
        packSurfaceMatteAlbedoToSafeFloat(solidCell.matteAlbedoRgb, 0.0f, solidCell.opticalProperties.snowIceCover);
    return solidCell;
}

// Always builds and caches Pass 1 opaque solid heightfield geometry ONCE for every ice-free Water 4..32 m chunk.
inline void buildStaticWaterHeightfieldOpaquePassIfEligible(
    CachedDynamicChunkBase& baseInOut, glm::vec4 chunk,
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow) {
    baseInOut.staticWaterHeightfieldOpaquePass.reset();
    baseInOut.checkedStaticWaterOpaquePass = true;
    if (localFlow.fluidKind != engine::surfaceExplorer::SurfaceFlowFluidKind::Water ||
        chunk.z > maximumTranslucentWaterChunkMeters || baseInOut.continuousHeightfieldTemplates.empty()) {
        return;
    }
    if (scanHeightfieldTemplatesForFloatingSeaIce(baseInOut.continuousHeightfieldTemplates)) {
        return;
    }

    auto staticPass = std::make_shared<CachedDynamicWaterHeightfieldOpaquePass>();
    const double waveHeightMarginMeters = 2.0 * std::max(0.0, localFlow.peakWaveHeightMeters);
    for (std::size_t paddedRow = 0U; paddedRow < heightfieldPaddedVerticesPerSide; ++paddedRow) {
        const bool interiorRow = paddedRow >= 1U && paddedRow <= heightfieldVerticesPerSide;
        for (std::size_t paddedColumn = 0U; paddedColumn < heightfieldPaddedVerticesPerSide; ++paddedColumn) {
            const bool interiorColumn = paddedColumn >= 1U && paddedColumn <= heightfieldVerticesPerSide;
            const std::size_t paddedIndex = paddedRow * heightfieldPaddedVerticesPerSide + paddedColumn;
            const DynamicFlowCellTemplate& vertexTemplate = baseInOut.continuousHeightfieldTemplates[paddedIndex];
            double opaqueElevationMeters = vertexTemplate.baseElevationMeters;
            const SampledSurfaceCell baseCell{
                .surfaceTemperatureKelvin = vertexTemplate.baseTemperatureKelvin,
                .matteAlbedoRgb = vertexTemplate.baseMatteAlbedoRgb,
                .opticalProperties = vertexTemplate.baseOpticalProperties,
            };
            const SampledSurfaceCell opaqueCell =
                resolveStaticWaterOpaqueCellFromBase(baseCell, vertexTemplate, &opaqueElevationMeters);
            staticPass->seabedElevations[paddedIndex] = static_cast<float>(opaqueElevationMeters);
            if (interiorRow && interiorColumn) {
                staticPass->hasPotentialDynamicShoreWetting =
                    staticPass->hasPotentialDynamicShoreWetting ||
                    cellTemplateHasPotentialDynamicShoreWetting(vertexTemplate, localFlow, waveHeightMarginMeters);
                const std::size_t vertexIndex = (paddedRow - 1U) * heightfieldVerticesPerSide + (paddedColumn - 1U);
                staticPass->seabedTemperatures[vertexIndex] = packSurfaceTemperatureAndAttributesToSafeFloat(
                    opaqueCell.surfaceTemperatureKelvin, opaqueCell.opticalProperties);
                staticPass->seabedAlbedos[vertexIndex] = opaqueCell.packedMatteAlbedo;
            }
        }
    }
    writeSurfaceChunkLayerCoverPadding(baseInOut.chunkLayerCoverWords, staticPass->seabedTemperatures,
                                       staticPass->seabedAlbedos);
    resetContinuousHeightfieldChunkOutput(staticPass->opaqueGeometry);
    commitContinuousHeightfieldRoofWords(staticPass->opaqueGeometry, chunk, staticPass->seabedElevations,
                                         staticPass->seabedTemperatures, staticPass->seabedAlbedos,
                                         baseInOut.geologicalStructureWord);
    staticPass->opaqueGeometry.geometryRevision = allocateNextSurfaceChunkGeometryRevision();
    updateEstimatedSurfaceChunkBytes(staticPass->opaqueGeometry);
    staticPass->valid = true;
    baseInOut.staticWaterHeightfieldOpaquePass = std::move(staticPass);
}

} // namespace derivean::render::world
