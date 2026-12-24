#pragma once

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "regional-surface-geometry/fn/PackSurfaceTemperatureAndAttributes.hpp"
#include "surface-chunk-cache/fn/BakeContinuousHeightfieldChunk.hpp"
#include "surface-chunk-cache/fn/BuildTranslucentWaterChunkOverlay.hpp"
#include "surface-chunk-cache/fn/SampleDynamicFlowCellInternal.hpp"
#include "surface-chunk-cache/schema/CachedDynamicChunkBase.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"
#include "surface-relief/fn/ApplyLocalFlowOverlayToSurfaceSample.hpp"
#include "surface-relief/fn/CompositeWaterFlowSeaIceOverlay.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/fn/SurfaceOpticalPropertiesHelpers.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <vector>

namespace derivean::render::world {

struct EvaluatedDynamicIceFreeWaterSample {
    TranslucentWaterSample waterSample{};
    double pureLiquidWaterElevationMeters = 0.0;
    double effectiveBlendWeight = 0.0;
    float flowTemperatureKelvin = 0.0f;
    bool isDryCoastalWaterCell = false;
};

// Fast Pass-2-only translucent water evaluator for ice-free Water dynamic chunks whose Pass 1 solid seabed is cached.
[[nodiscard]] inline EvaluatedDynamicIceFreeWaterSample evaluateDynamicIceFreeWaterSampleOnly(
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow, const DynamicFlowCellTemplate& flowTemplate,
    bool evaluateOpenWaterWaves, bool evaluateBreakingFoam) noexcept {
    const auto makeOuterSample = [&]() noexcept {
        return EvaluatedDynamicIceFreeWaterSample{
            .waterSample =
                detail::makeOuterDynamicWaterSample(localFlow, flowTemplate, flowTemplate.baseTemperatureKelvin),
            .pureLiquidWaterElevationMeters = flowTemplate.baseElevationMeters,
            .flowTemperatureKelvin = flowTemplate.baseTemperatureKelvin,
        };
    };
    if (flowTemplate.southWestIndex == invalidLocalFlowCellIndex) {
        return makeOuterSample();
    }
    double patchElevation = 0.0;
    const auto blended = detail::sampleFlowTemplateAttributes(localFlow, flowTemplate, patchElevation);
    const double effectiveBlend = engine::surfaceExplorer::resolveLocalFlowOverlayBlendWeight(
        localFlow, blended, static_cast<double>(flowTemplate.blendWeight));
    if (!(effectiveBlend > 0.0)) {
        return makeOuterSample();
    }
    const bool isDryCoastalWaterCell =
        !(blended.mobileDepthMeters > 0.0f) && !flowTemplate.oceanSurfaceDecomposition.hasWater;
    const float blendFloat = static_cast<float>(effectiveBlend);
    double finalElevation = isDryCoastalWaterCell ? flowTemplate.baseElevationMeters : patchElevation;
    float finalTemperature = blended.temperatureKelvin;
    if (blendFloat < 1.0f) {
        const double outerBaseElevation = detail::resolveDynamicFlowOuterBaseElevationMeters(
            localFlow, flowTemplate, false, blended.mobileDepthMeters > 0.0f);
        if (!isDryCoastalWaterCell) {
            finalElevation = outerBaseElevation + effectiveBlend * (patchElevation - outerBaseElevation);
        }
        finalTemperature = flowTemplate.baseTemperatureKelvin +
                           blendFloat * (blended.temperatureKelvin - flowTemplate.baseTemperatureKelvin);
    }
    float breakingFoamFraction = 0.0f;
    if (evaluateOpenWaterWaves) {
        engine::surfaceExplorer::applyDispersiveWavesWhitecapAndSeaIceOnDynamicWater(
            localFlow, flowTemplate.oceanSurfaceDecomposition, flowTemplate.surfaceDirectionUnit, effectiveBlend, false,
            finalElevation, nullptr, nullptr, evaluateBreakingFoam ? &breakingFoamFraction : nullptr, nullptr, nullptr,
            nullptr, &blended.waveExposureFraction, &blended.shallowWaterBreakingFoamFraction);
    }
    const float effectiveWaveExposure =
        detail::resolveBlendedDynamicWaveExposureFraction(effectiveBlend, blended.waveExposureFraction);
    return EvaluatedDynamicIceFreeWaterSample{
        .waterSample = detail::makeBlendedDynamicWaterSample(
            localFlow, flowTemplate, effectiveBlend, blended.mobileDepthMeters, finalElevation, finalTemperature, 0.0,
            0.0, 0.0f, breakingFoamFraction, effectiveWaveExposure),
        .pureLiquidWaterElevationMeters = finalElevation,
        .effectiveBlendWeight = effectiveBlend,
        .flowTemperatureKelvin = finalTemperature,
        .isDryCoastalWaterCell = isDryCoastalWaterCell,
    };
}

// Evaluates Pass 1 solid roof temperature/optical and albedo words for a statically-dry shoreline sample that is
// dynamically flooded or capillary-swashed by live water flow, without touching static geometry, walls, or skirts.
[[nodiscard]] inline bool evaluateDynamicShoreWettedOpaqueCell(const DynamicFlowCellTemplate& flowTemplate,
                                                               const SampledSurfaceCell& staticOpaqueCell,
                                                               const EvaluatedDynamicIceFreeWaterSample& evaluatedWater,
                                                               SampledSurfaceCell& wettedCellOut) noexcept {
    if (flowTemplate.oceanSurfaceDecomposition.hasWater) {
        return false;
    }
    if (evaluatedWater.waterSample.hasWater) {
        SampledSurfaceCell submergedBaseCell = staticOpaqueCell;
        submergedBaseCell.surfaceTemperatureKelvin = evaluatedWater.flowTemperatureKelvin;
        submergedBaseCell.opticalProperties = engine::surfaceExplorer::applyWaterFlowOverlaySurfaceOpticalProperties(
            flowTemplate.baseOpticalProperties, static_cast<float>(evaluatedWater.effectiveBlendWeight),
            evaluatedWater.waterSample.waterDepthMeters, 0.0f, evaluatedWater.flowTemperatureKelvin);
        wettedCellOut = resolveOpaquePassSolidCellForTranslucentWater(
            submergedBaseCell, flowTemplate.baseElevationMeters, evaluatedWater.waterSample, false);
        return true;
    }
    if (!(evaluatedWater.effectiveBlendWeight > 0.0)) {
        return false;
    }
    const double referenceWaterElevationMeters =
        engine::surfaceExplorer::resolveDryAboveWaterlineReferenceElevationMeters(
            flowTemplate.oceanSurfaceDecomposition, flowTemplate.baseElevationMeters,
            evaluatedWater.pureLiquidWaterElevationMeters, evaluatedWater.isDryCoastalWaterCell);
    const double rawHeightAboveWaterlineMeters = flowTemplate.baseElevationMeters - referenceWaterElevationMeters;
    const double heightAboveWaterlineMeters = evaluatedWater.isDryCoastalWaterCell
                                                  ? rawHeightAboveWaterlineMeters
                                                  : std::max(0.0, rawHeightAboveWaterlineMeters);
    if (!(heightAboveWaterlineMeters >= 0.0 && heightAboveWaterlineMeters < 0.35)) {
        return false;
    }
    PackedAlbedoCache albedoCache{};
    wettedCellOut = detail::makeDryAboveWaterlineBeachCell(
        flowTemplate, flowTemplate.baseElevationMeters, evaluatedWater.pureLiquidWaterElevationMeters,
        evaluatedWater.isDryCoastalWaterCell, evaluatedWater.flowTemperatureKelvin, evaluatedWater.effectiveBlendWeight,
        albedoCache);
    return wettedCellOut.packedMatteAlbedo != staticOpaqueCell.packedMatteAlbedo ||
           packSampledCellTemperatureWord(wettedCellOut) != packSampledCellTemperatureWord(staticOpaqueCell);
}

// Reuses cached Pass 1 static walls, seam skirts, gaps, and corner elevations verbatim while writing only updated
// roof temperature/optical and albedo words for a dynamically wetted 4 m shoreline voxel chunk.
inline void writePatchedDynamicShoreVoxelOpaquePass(CachedSurfaceChunkGeometry& output, glm::vec4 chunk,
                                                    const CachedDynamicWaterVoxelOpaquePass& staticPass,
                                                    const SampledChunkCells& patchedCells) {
    output.heightfieldRoofWords.clear();
    output.gapWords = staticPass.opaqueGeometry.gapWords;
    output.wallWords = staticPass.opaqueGeometry.wallWords;
    if (staticPass.opaqueGeometry.roofKind == SurfaceChunkRoofKind::Mixed &&
        staticPass.opaqueGeometry.mixedRoofWords.size() == mixedSurfaceChunkDrawWords) {
        output.roofKind = SurfaceChunkRoofKind::Mixed;
        output.mixedRoofWords = staticPass.opaqueGeometry.mixedRoofWords;
        constexpr std::size_t temperatureWordOffset = 1U + waterVoxelRoofCellWords;
        constexpr std::size_t albedoWordOffset = temperatureWordOffset + waterVoxelRoofCellWords;
        for (std::size_t wordIndex = 0U; wordIndex < waterVoxelRoofCellWords; ++wordIndex) {
            const std::size_t base = wordIndex * 4U;
            output.mixedRoofWords[temperatureWordOffset + wordIndex] = {
                packSampledCellTemperatureWord(patchedCells[base]),
                packSampledCellTemperatureWord(patchedCells[base + 1U]),
                packSampledCellTemperatureWord(patchedCells[base + 2U]),
                packSampledCellTemperatureWord(patchedCells[base + 3U]),
            };
            output.mixedRoofWords[albedoWordOffset + wordIndex] = {
                resolveSampledCellPackedAlbedo(patchedCells[base]),
                resolveSampledCellPackedAlbedo(patchedCells[base + 1U]),
                resolveSampledCellPackedAlbedo(patchedCells[base + 2U]),
                resolveSampledCellPackedAlbedo(patchedCells[base + 3U]),
            };
        }
        return;
    }

    const SampledSurfaceCell& firstCell = patchedCells.front();
    const float firstTemperatureWord = packSampledCellTemperatureWord(firstCell);
    const float firstAlbedoWord = resolveSampledCellPackedAlbedo(firstCell);
    bool allUniform = true;
    for (std::size_t cellIndex = 1U; cellIndex < patchedCells.size(); ++cellIndex) {
        if (packSampledCellTemperatureWord(patchedCells[cellIndex]) != firstTemperatureWord ||
            resolveSampledCellPackedAlbedo(patchedCells[cellIndex]) != firstAlbedoWord) {
            allUniform = false;
            break;
        }
    }
    if (allUniform) {
        output.roofKind = staticPass.opaqueGeometry.roofKind;
        output.uniformRoofWords = staticPass.opaqueGeometry.uniformRoofWords;
        output.uniformRoofWords[1U].y = firstTemperatureWord;
        output.uniformRoofWords[1U].z = firstAlbedoWord;
        output.mixedRoofWords.clear();
        return;
    }

    output.roofKind = SurfaceChunkRoofKind::Mixed;
    output.mixedRoofWords.clear();
    output.mixedRoofWords.reserve(mixedSurfaceChunkDrawWords);
    output.mixedRoofWords.push_back(chunk);
    const auto appendCellScalars = [&](auto&& readScalar) {
        for (std::size_t cellIndex = 0U; cellIndex < patchedCells.size(); cellIndex += 4U) {
            output.mixedRoofWords.emplace_back(
                readScalar(patchedCells[cellIndex]), readScalar(patchedCells[cellIndex + 1U]),
                readScalar(patchedCells[cellIndex + 2U]), readScalar(patchedCells[cellIndex + 3U]));
        }
    };
    appendCellScalars([](const SampledSurfaceCell& cell) noexcept {
        return static_cast<float>(engine::surfaceExplorer::surfaceVoxelColumnElevationMeters(cell.column));
    });
    appendCellScalars(packSampledCellTemperatureWord);
    appendCellScalars(resolveSampledCellPackedAlbedo);
    const auto& cornerElevations = staticPass.opaqueContinuousGrid.cornerElevationsMeters;
    for (std::size_t wordIndex = 0U; wordIndex < heightfieldPaddedElevationWords; ++wordIndex) {
        const std::size_t base = wordIndex * 4U;
        output.mixedRoofWords.emplace_back(cornerElevations[base], cornerElevations[base + 1U],
                                           cornerElevations[base + 2U], cornerElevations[base + 3U]);
    }
}

} // namespace derivean::render::world
