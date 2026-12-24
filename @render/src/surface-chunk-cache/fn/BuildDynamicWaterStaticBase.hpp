#pragma once

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "regional-surface-geometry/fn/PackSurfaceTemperatureAndAttributes.hpp"
#include "surface-chunk-cache/fn/AppendWaterHeightfieldSeamSkirt.hpp"
#include "surface-chunk-cache/fn/BakeContinuousHeightfieldChunk.hpp"
#include "surface-chunk-cache/fn/BakeSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/fn/BuildTranslucentWaterChunkOverlay.hpp"
#include "surface-chunk-cache/fn/EvaluateDynamicMagmaHeightfield.hpp"
#include "surface-chunk-cache/schema/CachedDynamicChunkBase.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <utility>

namespace derivean::render::world {

inline constexpr double staticWaterOpaqueCacheMarginMeters = 4.0;

struct StaticWaterOpaquePassEligibility {
    bool allDeepStaticWater = true;
    bool allHighDryLand = true;
};

inline void accumulateStaticWaterOpaqueEligibility(const DynamicFlowCellTemplate& cellTemplate,
                                                   const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow,
                                                   double waveHeightMarginMeters,
                                                   StaticWaterOpaquePassEligibility& eligibilityInOut) noexcept {
    if (!eligibilityInOut.allDeepStaticWater && !eligibilityInOut.allHighDryLand) {
        return;
    }
    const auto& ocean = cellTemplate.oceanSurfaceDecomposition;
    if (isFloatingSeaIceHeightfieldSample(ocean)) {
        eligibilityInOut.allDeepStaticWater = false;
        eligibilityInOut.allHighDryLand = false;
        return;
    }
    const double minimumSafeDepthMeters =
        std::max({staticWaterOpaqueCacheMarginMeters, 2.0 * static_cast<double>(ocean.oceanSignificantWaveHeightMeters),
                  waveHeightMarginMeters});
    const double staticWaterDepthMeters = std::min(
        ocean.effectiveWaterDepthMeters, ocean.waterSurfaceReferenceElevationMeters - ocean.solidBedElevationMeters);
    const std::size_t flowGridStride = localFlow.gridSideCells;
    const std::size_t flowCellCount = flowGridStride * flowGridStride;
    bool anyFlowCornerWet = false;
    bool allFlowCornersDeep = true;
    if (cellTemplate.southWestIndex != invalidLocalFlowCellIndex && flowGridStride > 0U &&
        localFlow.mobileDepthMeters.size() >= flowCellCount) {
        const std::size_t southWestIndex = cellTemplate.southWestIndex;
        for (const std::size_t cornerIndex : {southWestIndex, southWestIndex + 1U, southWestIndex + flowGridStride,
                                              southWestIndex + flowGridStride + 1U}) {
            if (cornerIndex >= flowCellCount) {
                allFlowCornersDeep = false;
                continue;
            }
            const float mobileDepth = localFlow.mobileDepthMeters[cornerIndex];
            const bool initialWater =
                cornerIndex < localFlow.initialWaterMask.size() && localFlow.initialWaterMask[cornerIndex] != 0U;
            anyFlowCornerWet = anyFlowCornerWet || mobileDepth > 0.0f || initialWater;
            allFlowCornersDeep =
                allFlowCornersDeep && (static_cast<double>(mobileDepth) >= staticWaterOpaqueCacheMarginMeters);
        }
    }
    if (!ocean.hasWater || !(staticWaterDepthMeters >= minimumSafeDepthMeters) || !allFlowCornersDeep) {
        eligibilityInOut.allDeepStaticWater = false;
    }
    const double minimumSafeDryClearanceMeters = std::max(staticWaterOpaqueCacheMarginMeters, waveHeightMarginMeters);
    const bool aboveNearbyWater =
        !ocean.hasNearbyWaterSurface ||
        cellTemplate.baseElevationMeters >= ocean.waterSurfaceReferenceElevationMeters + minimumSafeDryClearanceMeters;
    const bool aboveDynamicWater =
        !localFlow.hasActiveMobileFlow || !std::isfinite(localFlow.maximumElevationMeters) ||
        cellTemplate.baseElevationMeters >= localFlow.maximumElevationMeters + minimumSafeDryClearanceMeters;
    if (ocean.hasWater || anyFlowCornerWet || !aboveNearbyWater || !aboveDynamicWater) {
        eligibilityInOut.allHighDryLand = false;
    }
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
    StaticWaterOpaquePassEligibility eligibility{};
    const double waveHeightMarginMeters = 2.0 * std::max(0.0, localFlow.peakWaveHeightMeters);
    for (const auto& cellTemplate : baseInOut.interiorTemplates) {
        accumulateStaticWaterOpaqueEligibility(cellTemplate, localFlow, waveHeightMarginMeters, eligibility);
    }
    for (const auto& cornerTemplate : baseInOut.cornerTemplates) {
        accumulateStaticWaterOpaqueEligibility(cornerTemplate, localFlow, waveHeightMarginMeters, eligibility);
    }
    for (const auto& borderEntry : baseInOut.borderTemplates) {
        accumulateStaticWaterOpaqueEligibility(borderEntry.flowTemplate, localFlow, waveHeightMarginMeters,
                                               eligibility);
    }
    if (!eligibility.allDeepStaticWater && !eligibility.allHighDryLand) {
        return;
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
                                           radiusMeters, false, hintTriangleIndex, &staticPass->opaqueContinuousGrid);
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
    StaticWaterOpaquePassEligibility eligibility{};
    const double waveHeightMarginMeters = 2.0 * std::max(0.0, localFlow.peakWaveHeightMeters);
    for (const auto& vertexTemplate : baseInOut.continuousHeightfieldTemplates) {
        accumulateStaticWaterOpaqueEligibility(vertexTemplate, localFlow, waveHeightMarginMeters, eligibility);
    }
    if (!eligibility.allDeepStaticWater && !eligibility.allHighDryLand) {
        return;
    }
    detectNeighborChunkSeaIceBorders(chunk, &planetary, &explorer, radiusMeters, hintTriangleIndex,
                                     sideBordersCombinedSeaIce);

    auto staticPass = std::make_shared<CachedDynamicWaterHeightfieldOpaquePass>();
    staticPass->sideBordersCombinedSeaIce = sideBordersCombinedSeaIce;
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
                const std::size_t vertexIndex = (paddedRow - 1U) * heightfieldVerticesPerSide + (paddedColumn - 1U);
                staticPass->seabedTemperatures[vertexIndex] = packSurfaceTemperatureAndAttributesToSafeFloat(
                    opaqueCell.surfaceTemperatureKelvin, opaqueCell.opticalProperties);
                staticPass->seabedAlbedos[vertexIndex] = opaqueCell.packedMatteAlbedo;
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
