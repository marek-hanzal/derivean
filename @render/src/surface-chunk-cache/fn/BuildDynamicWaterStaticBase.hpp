#pragma once

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "regional-surface-geometry/fn/PackSurfaceTemperatureAndAttributes.hpp"
#include "surface-chunk-cache/fn/AppendWaterHeightfieldSeamSkirt.hpp"
#include "surface-chunk-cache/fn/BakeContinuousHeightfieldChunk.hpp"
#include "surface-chunk-cache/fn/BakeSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/fn/BuildTranslucentWaterChunkOverlay.hpp"
#include "surface-chunk-cache/fn/HashSurfaceChunkKeys.hpp"
#include "surface-chunk-cache/schema/CachedDynamicChunkBase.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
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
                                                             false, opaqueElevationMetersOut);
    }
    if (opaqueElevationMetersOut != nullptr) {
        *opaqueElevationMetersOut = flowTemplate.baseElevationMeters;
    }
    SampledSurfaceCell solidCell = baseCell;
    solidCell.packedMatteAlbedo = packSurfaceMatteAlbedoToSafeFloat(solidCell.matteAlbedoRgb, 0.0f, false,
                                                                    solidCell.opticalProperties.snowIceCover);
    return solidCell;
}

// Always builds and caches Pass 1 opaque solid geometry ONCE for every ice-free Water 4 m dynamic voxel chunk
// (deep ocean, shallow shelf, shoreline, beach, and sea-cliff edge) so wave ticks never re-bake walls or seam skirts.
inline void buildStaticWaterVoxelOpaquePassIfEligible(
    CachedDynamicChunkBase& baseInOut, const engine::surfaceExplorer::SurfaceRelief& relief,
    const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary,
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters, std::uint32_t& hintTriangleIndex) {
    baseInOut.staticWaterVoxelOpaquePass.reset();
    baseInOut.checkedStaticWaterOpaquePass = true;
    if (localFlow.fluidKind != engine::surfaceExplorer::SurfaceFlowFluidKind::Water ||
        baseInOut.chunk.z > maximumTranslucentWaterChunkMeters || baseInOut.isContinuousHeightfield) {
        return;
    }
    const double waveHeightMarginMeters = 2.0 * std::max(0.0, localFlow.peakWaveHeightMeters);
    bool hasPotentialShoreWetting = false;
    for (const auto& cellTemplate : baseInOut.interiorTemplates) {
        if (isFloatingSeaIceHeightfieldSample(cellTemplate.oceanSurfaceDecomposition)) {
            return;
        }
        hasPotentialShoreWetting = hasPotentialShoreWetting || cellTemplateHasPotentialDynamicShoreWetting(
                                                                   cellTemplate, localFlow, waveHeightMarginMeters);
    }
    for (const auto& cornerTemplate : baseInOut.cornerTemplates) {
        if (isFloatingSeaIceHeightfieldSample(cornerTemplate.oceanSurfaceDecomposition)) {
            return;
        }
    }
    for (const auto& borderEntry : baseInOut.borderTemplates) {
        if (isFloatingSeaIceHeightfieldSample(borderEntry.flowTemplate.oceanSurfaceDecomposition)) {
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
    staticPass->hasPotentialDynamicShoreWetting = hasPotentialShoreWetting;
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

    bakeSampledSurfaceChunk(staticPass->opaqueGeometry, baseInOut.chunk, staticPass->opaqueSolidCells,
                            staticPass->opaqueBorderLines, radiusMeters, {}, &staticPass->opaqueContinuousGrid);
    if (bordersContinuousHeightfield) {
        for (const auto& descriptor : surfaceBorderSideDescriptors) {
            if (surfaceBorderSideIsOwned(edgeFlags, descriptor.sideBit) && (edgeFlags & descriptor.sideBit) != 0U) {
                appendHeightfieldSeamSkirt(staticPass->opaqueGeometry.wallWords, baseInOut.chunk, descriptor,
                                           &staticPass->opaqueSolidCells, nullptr, relief, *planetary, explorer,
                                           radiusMeters, false, hintTriangleIndex, &staticPass->opaqueContinuousGrid);
            }
        }
    }
    staticPass->opaqueGeometry.geometryRevision = allocateNextSurfaceChunkGeometryRevision();
    updateEstimatedSurfaceChunkBytes(staticPass->opaqueGeometry);
    staticPass->valid = true;
    baseInOut.staticWaterVoxelOpaquePass = std::move(staticPass);
}

// Always builds and caches Pass 1 opaque solid heightfield geometry ONCE for every ice-free Water 8..32 m chunk.
inline void buildStaticWaterHeightfieldOpaquePassIfEligible(
    CachedDynamicChunkBase& baseInOut, glm::vec4 chunk,
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary,
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters, std::uint32_t& hintTriangleIndex) {
    baseInOut.staticWaterHeightfieldOpaquePass.reset();
    baseInOut.checkedStaticWaterOpaquePass = true;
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
    resetContinuousHeightfieldChunkOutput(staticPass->opaqueGeometry);
    commitContinuousHeightfieldRoofWords(staticPass->opaqueGeometry, chunk, staticPass->seabedElevations,
                                         staticPass->seabedTemperatures, staticPass->seabedAlbedos);
    staticPass->opaqueGeometry.geometryRevision = allocateNextSurfaceChunkGeometryRevision();
    updateEstimatedSurfaceChunkBytes(staticPass->opaqueGeometry);
    staticPass->valid = true;
    baseInOut.staticWaterHeightfieldOpaquePass = std::move(staticPass);
}

} // namespace derivean::render::world
