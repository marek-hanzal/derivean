#pragma once

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "surface-chunk-cache/fn/AppendWaterHeightfieldSeamSkirt.hpp"
#include "surface-chunk-cache/fn/BakeSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/fn/BuildTranslucentWaterChunkOverlay.hpp"
#include "surface-chunk-cache/fn/BuildVoxelWaterChunkGeometry.hpp"
#include "surface-chunk-cache/fn/SampleDynamicFlowCellInternal.hpp"
#include "surface-chunk-cache/schema/CachedDynamicChunkBase.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-relief/fn/CompositeWaterFlowSeaIceOverlay.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"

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

// Fast Pass-2-only translucent water evaluator for ice-free Water dynamic chunks whose Pass 1 solid seabed is cached.
[[nodiscard]] inline TranslucentWaterSample evaluateDynamicIceFreeWaterSampleOnly(
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow, const DynamicFlowCellTemplate& flowTemplate,
    bool evaluateOpenWaterWaves, bool evaluateBreakingFoam) noexcept {
    if (flowTemplate.southWestIndex == invalidLocalFlowCellIndex) {
        return detail::makeOuterDynamicWaterSample(localFlow, flowTemplate, flowTemplate.baseTemperatureKelvin);
    }
    double patchElevation = 0.0;
    const auto blended = detail::sampleFlowTemplateAttributes(localFlow, flowTemplate, patchElevation);
    const double effectiveBlend = engine::surfaceExplorer::resolveLocalFlowOverlayBlendWeight(
        localFlow, blended, static_cast<double>(flowTemplate.blendWeight));
    if (!(effectiveBlend > 0.0)) {
        return detail::makeOuterDynamicWaterSample(localFlow, flowTemplate, flowTemplate.baseTemperatureKelvin);
    }
    const double outerBaseElevation = detail::resolveDynamicFlowOuterBaseElevationMeters(
        localFlow, flowTemplate, false, blended.mobileDepthMeters > 0.0f);
    double finalElevation = outerBaseElevation + effectiveBlend * (patchElevation - outerBaseElevation);
    const float finalTemperature =
        flowTemplate.baseTemperatureKelvin +
        static_cast<float>(effectiveBlend) * (blended.temperatureKelvin - flowTemplate.baseTemperatureKelvin);
    float breakingFoamFraction = 0.0f;
    if (evaluateOpenWaterWaves) {
        engine::surfaceExplorer::applyDispersiveWavesWhitecapAndSeaIceOnDynamicWater(
            localFlow, flowTemplate.oceanSurfaceDecomposition, flowTemplate.surfaceDirectionUnit, effectiveBlend, false,
            finalElevation, nullptr, nullptr, evaluateBreakingFoam ? &breakingFoamFraction : nullptr, nullptr, nullptr,
            nullptr, &blended.waveExposureFraction, &blended.shallowWaterBreakingFoamFraction);
    }
    const float effectiveWaveExposure =
        detail::resolveBlendedDynamicWaveExposureFraction(effectiveBlend, blended.waveExposureFraction);
    return detail::makeBlendedDynamicWaterSample(localFlow, flowTemplate, effectiveBlend, blended.mobileDepthMeters,
                                                 finalElevation, finalTemperature, 0.0, 0.0, 0.0f, breakingFoamFraction,
                                                 effectiveWaveExposure);
}

inline void bakeDynamicWaterVoxelFromStaticBase(CachedSurfaceChunkGeometry& output, const CachedDynamicChunkBase& base,
                                                const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary,
                                                const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow,
                                                double radiusMeters) {
    constexpr int cellsPerSide = static_cast<int>(engine::surfaceExplorer::cellsPerSurfaceChunkSide);
    constexpr std::size_t sideCells = engine::surfaceExplorer::cellsPerSurfaceChunkSide;
    const auto& staticPass = *base.staticWaterVoxelOpaquePass;
    output.roofKind = staticPass.roofKind;
    output.uniformRoofWords = staticPass.uniformRoofWords;
    output.mixedRoofWords = staticPass.mixedRoofWords;
    output.heightfieldRoofWords.clear();
    output.gapWords = staticPass.gapWords;
    output.wallWords = staticPass.wallWords;
    output.waterSurfaceWords.clear();
    output.waterVoxelRoofWords.clear();
    output.waterWallWords.clear();

    thread_local TranslucentWaterChunkGrid waterGrid{};
    thread_local VoxelWaterChunkSamples voxelWaterSamples{};
    voxelWaterSamples.anyWaterSample = false;
    bool initializedWaterGrid = false;
    for (std::size_t cellIndex = 0U; cellIndex < staticPass.opaqueSolidCells.size(); ++cellIndex) {
        const TranslucentWaterSample cellWaterSample =
            evaluateDynamicIceFreeWaterSampleOnly(localFlow, base.interiorTemplates[cellIndex], false, false);
        recordVoxelWaterInteriorCellSample(voxelWaterSamples, waterGrid, initializedWaterGrid, cellIndex,
                                           cellIndex / sideCells, cellIndex % sideCells, cellWaterSample);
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
                const TranslucentWaterSample borderWaterSample =
                    evaluateDynamicIceFreeWaterSampleOnly(localFlow, borderTemplate.flowTemplate, false, false);
                recordVoxelWaterBorderCellSample(voxelWaterSamples, descriptor.sideBit, offset, width,
                                                 borderWaterSample);
            }
        }
    }

    for (std::size_t paddedRow = 0U; paddedRow < heightfieldPaddedVerticesPerSide; ++paddedRow) {
        for (std::size_t paddedColumn = 0U; paddedColumn < heightfieldPaddedVerticesPerSide; ++paddedColumn) {
            const std::size_t cornerIndex = paddedRow * heightfieldPaddedVerticesPerSide + paddedColumn;
            const bool interiorVertex = paddedRow >= 1U && paddedRow <= heightfieldVerticesPerSide &&
                                        paddedColumn >= 1U && paddedColumn <= heightfieldVerticesPerSide;
            const TranslucentWaterSample cornerWaterSample = evaluateDynamicIceFreeWaterSampleOnly(
                localFlow, base.cornerTemplates[cornerIndex], true, interiorVertex);
            recordTranslucentWaterSampleIfPresent(waterGrid, initializedWaterGrid, paddedRow, paddedColumn,
                                                  cornerWaterSample);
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
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow) {
    constexpr int cellsPerSide = static_cast<int>(engine::surfaceExplorer::cellsPerSurfaceChunkSide);
    const auto& staticPass = *base.staticWaterHeightfieldOpaquePass;
    output.heightfieldRoofWords = staticPass.heightfieldRoofWords;
    if (!output.heightfieldRoofWords.empty()) {
        output.heightfieldRoofWords[0U].w = base.chunk.w;
    }

    thread_local TranslucentWaterChunkGrid waterGrid{};
    bool initializedWaterGrid = false;
    for (std::size_t paddedRow = 0U; paddedRow < heightfieldPaddedVerticesPerSide; ++paddedRow) {
        const int gridRow = static_cast<int>(paddedRow) - 1;
        const bool interiorRow = gridRow >= 0 && gridRow <= cellsPerSide;
        for (std::size_t paddedColumn = 0U; paddedColumn < heightfieldPaddedVerticesPerSide; ++paddedColumn) {
            const int gridColumn = static_cast<int>(paddedColumn) - 1;
            const bool interiorColumn = gridColumn >= 0 && gridColumn <= cellsPerSide;
            const std::size_t paddedIndex = paddedRow * heightfieldPaddedVerticesPerSide + paddedColumn;
            const TranslucentWaterSample sample = evaluateDynamicIceFreeWaterSampleOnly(
                localFlow, base.continuousHeightfieldTemplates[paddedIndex], true, interiorRow && interiorColumn);
            recordTranslucentWaterSampleIfPresent(waterGrid, initializedWaterGrid, paddedRow, paddedColumn, sample);
        }
    }

    if (initializedWaterGrid) {
        bakeWaterSurfaceChunkWords(output.waterSurfaceWords, base.chunk, waterGrid);
        appendWaterHeightfieldClosureSkirts(output.wallWords, base.chunk, staticPass.seabedElevations,
                                            staticPass.seabedTemperatures, staticPass.seabedAlbedos, waterGrid,
                                            staticPass.sideBordersCombinedSeaIce);
    }
    updateEstimatedSurfaceChunkBytes(output);
}

} // namespace derivean::render::world
