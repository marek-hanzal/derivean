// Cohesive fluid-only ColumnContextClipmap cell updater (302 lines): patches live shallow-water and molten fluid
// channels onto cached column cells without re-evaluating static planetary solid terrain or stratigraphy.
#include "sparse-sdf/fn/SampleColumnContextClipmapCell.hpp"

#include "branchless-math/fn/BranchlessBitMath.hpp"
#include "branchless-math/fn/BranchlessSelection.hpp"
#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "sparse-sdf/fn/PackColumnContextFluidChannels.hpp"
#include "surface-relief/constant/SurfaceMatterClassConstants.hpp"
#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/fn/InternalLocalFlowBilinearStencil.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::terrain::sparseSdf {
namespace {

[[nodiscard]] bool didFluidPatchMutateSolidOrThermalState(const GpuColumnContextCell& cell, float previousSolidBed,
                                                          float previousClipmapSurface,
                                                          float previousClipmapSkin) noexcept {
    return std::abs(cell.elevationAndWater.x - previousSolidBed) > 1.0e-3f ||
           std::abs(cell.clipmapSurfaceElevationMeters - previousClipmapSurface) > 1.0e-3f ||
           std::abs(cell.clipmapSkinTemperatureKelvin - previousClipmapSkin) > 1.0f;
}

void restoreBaselineCellFields(GpuColumnContextCell& cellInOut, const BaselineColumnFluidState& baseline,
                               std::uint32_t preservedLowMetadata) noexcept {
    cellInOut.elevationAndWater.x = baseline.solidBedElevationMeters;
    cellInOut.elevationAndWater.y = baseline.baseMacroElevationMeters;
    cellInOut.elevationAndWater.z = baseline.fluidSurfaceElevationMeters;
    cellInOut.tectonicAndClimate.z = baseline.surfaceTemperatureKelvin;
    cellInOut.fluidOpticsAndVelocity.w = baseline.fluidFlowVelocityMetersPerSecond;
    cellInOut.fluidWaveAndFlow.x =
        baseline.oceanSignificantWaveHeightMeters * std::clamp(baseline.liveWaveExposureFraction, 0.0f, 1.0f);
    cellInOut.fluidWaveAndFlow.y = baseline.oceanPeakWavePeriodSeconds;
    cellInOut.fluidWaveAndFlow.z = baseline.fluidDirectionEast;
    cellInOut.fluidWaveAndFlow.w = baseline.fluidDirectionSouth;
    cellInOut.fluidWetness = baseline.fluidWetness;
    cellInOut.waterDepthMeters = baseline.waterDepthMeters;
    cellInOut.fluidTemperatureKelvin = baseline.fluidTemperatureKelvin;
    cellInOut.packedFluidChannels = baseline.packedFluidChannels;
    cellInOut.packedMetadata = preservedLowMetadata | ((baseline.baseColumnFlags & sparseSdfColumnFlagsBitMask) << 24U);
    cellInOut.clipmapSurfaceElevationMeters = baseline.clipmapSurfaceElevationMeters;
    cellInOut.clipmapSkinTemperatureKelvin = baseline.clipmapSkinTemperatureKelvin;
}

} // namespace

bool updateColumnContextCellFluidOnly(GpuColumnContextCell& cellInOut, const BaselineColumnFluidState& baseline,
                                      double eastMeters, double southMeters,
                                      const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                      double planetRadiusMeters,
                                      const engine::surfaceExplorer::LocalSurfaceFlowSnapshot* localFlow) noexcept {
    using namespace engine::surfaceExplorer;
    using namespace engine::terrainArchetypes;
    if (!baseline.valid) {
        return false;
    }

    const float previousSolidBed = cellInOut.elevationAndWater.x;
    const float previousClipmapSurface = cellInOut.clipmapSurfaceElevationMeters;
    const float previousClipmapSkin = cellInOut.clipmapSkinTemperatureKelvin;
    const std::uint32_t preservedLowMetadata = cellInOut.packedMetadata & sparseSdfColumnMetadataPreservedLowMask;

    restoreBaselineCellFields(cellInOut, baseline, preservedLowMetadata);
    if (localFlow == nullptr || !hasValidLocalSurfaceFlowSnapshot(*localFlow)) {
        return didFluidPatchMutateSolidOrThermalState(cellInOut, previousSolidBed, previousClipmapSurface,
                                                      previousClipmapSkin);
    }

    float surfaceTemperatureKelvin = baseline.surfaceTemperatureKelvin;
    if (localFlow->useUniformAmbientShaderCooling) {
        surfaceTemperatureKelvin = evaluateAmbientQuiescentSkinTemperatureKelvin(*localFlow, surfaceTemperatureKelvin);
        cellInOut.tectonicAndClimate.z = surfaceTemperatureKelvin;
        cellInOut.fluidTemperatureKelvin =
            baseline.isMolten ? surfaceTemperatureKelvin : baseline.fluidTemperatureKelvin;
        cellInOut.clipmapSkinTemperatureKelvin = std::max(surfaceTemperatureKelvin, cellInOut.fluidTemperatureKelvin);
    }
    if (localFlow->ambientOnly) {
        return didFluidPatchMutateSolidOrThermalState(cellInOut, previousSolidBed, previousClipmapSurface,
                                                      previousClipmapSkin);
    }

    const core::Vector3Double unitDirection =
        detail::chartToUnitDirection(explorer, planetRadiusMeters, eastMeters, southMeters);
    const glm::dvec3 surfaceDirectionUnit{unitDirection.coordinateX, unitDirection.coordinateY,
                                          unitDirection.coordinateZ};
    engine::surfaceExplorer::detail::LocalFlowBilinearCellStencil stencil{};
    if (!engine::surfaceExplorer::detail::resolveLocalFlowBilinearCellStencil(*localFlow, surfaceDirectionUnit,
                                                                              stencil)) {
        return didFluidPatchMutateSolidOrThermalState(cellInOut, previousSolidBed, previousClipmapSurface,
                                                      previousClipmapSkin);
    }

    const std::size_t stride = stencil.stride;
    double patchElevationMeters = 0.0;
    const BlendedShorelineOverlayAttributes blended =
        sampleLocalFlowGridAttributes(*localFlow, stencil.firstRowIndex * stride + stencil.firstColumnIndex,
                                      stencil.firstRowIndex * stride + stencil.secondColumnIndex,
                                      stencil.secondRowIndex * stride + stencil.firstColumnIndex,
                                      stencil.secondRowIndex * stride + stencil.secondColumnIndex, stencil.weightEast,
                                      stencil.weightSouth, patchElevationMeters);

    const double radialClearance = localFlow->halfExtentMeters - stencil.radialDistanceMeters;
    double radialBlendWeight = 1.0;
    if (localFlow->edgeBlendMarginMeters > 0.0 && radialClearance < localFlow->edgeBlendMarginMeters) {
        const double normalized = std::clamp(radialClearance / localFlow->edgeBlendMarginMeters, 0.0, 1.0);
        radialBlendWeight =
            normalized * normalized * normalized * (10.0 - 15.0 * normalized + 6.0 * normalized * normalized);
    }
    const double blendWeight = resolveLocalFlowOverlayBlendWeight(*localFlow, blended, radialBlendWeight);
    if (!(blendWeight > 0.0)) {
        return didFluidPatchMutateSolidOrThermalState(cellInOut, previousSolidBed, previousClipmapSurface,
                                                      previousClipmapSkin);
    }

    float waveExposure = baseline.liveWaveExposureFraction;
    if (localFlow->waveExposureFraction.size() >= stride * stride && std::isfinite(blended.waveExposureFraction)) {
        const float targetExposure = std::clamp(blended.waveExposureFraction, 0.0f, 1.0f);
        waveExposure =
            std::clamp(waveExposure + static_cast<float>(blendWeight) * (targetExposure - waveExposure), 0.0f, 1.0f);
    }
    float breakingFoam = baseline.liveBreakingFoamFraction;
    if (localFlow->breakingFoamFraction.size() >= stride * stride &&
        std::isfinite(blended.shallowWaterBreakingFoamFraction)) {
        const float targetFoam = std::clamp(blended.shallowWaterBreakingFoamFraction, 0.0f, 1.0f);
        breakingFoam =
            std::clamp(breakingFoam + static_cast<float>(blendWeight) * (targetFoam - breakingFoam), 0.0f, 1.0f);
    }
    const double velocityEast = static_cast<double>(resolveBlendedSurfaceFlowVelocityComponentMetersPerSecond(
        blendWeight, blended.surfaceVelocityEastMetersPerSecond));
    const double velocitySouth = static_cast<double>(resolveBlendedSurfaceFlowVelocityComponentMetersPerSecond(
        blendWeight, blended.surfaceVelocitySouthMetersPerSecond));
    const float flowSpeed = std::max(baseline.fluidFlowVelocityMetersPerSecond,
                                     static_cast<float>(std::hypot(velocityEast, velocitySouth)));

    std::uint32_t columnFlags = baseline.baseColumnFlags &
                                ~(sparseSdfColumnFlagHasWater | sparseSdfColumnFlagConsolidatedSeaIce |
                                  sparseSdfColumnFlagHasActiveFluidSurface | sparseSdfColumnFlagIsOpaqueFluid) &
                                sparseSdfColumnFlagsBitMask;

    if (localFlow->fluidKind == SurfaceFlowFluidKind::Water) {
        const bool isDrainedWaterPatch =
            localFlow->mobileDepthMeters.size() >= stride * stride && !(blended.mobileDepthMeters > 0.0f);
        const double solidBed = static_cast<double>(baseline.solidBedElevationMeters);
        const double baseSurface =
            baseline.hasWater ? static_cast<double>(baseline.fluidSurfaceElevationMeters) : solidBed;
        const double effectivePatchElevation =
            isDrainedWaterPatch ? std::min(patchElevationMeters, baseSurface) : patchElevationMeters;
        const double blendedWaterElevation = baseSurface + blendWeight * (effectivePatchElevation - baseSurface);
        const double rawDynamicDepth = std::max(0.0, blendedWaterElevation - solidBed);
        const double effectiveDepth =
            baseline.hasWater
                ? rawDynamicDepth
                : std::min(static_cast<double>(std::max(0.0f, blended.mobileDepthMeters)), rawDynamicDepth);

        bool hasWater = baseline.hasWater;
        bool hasNearbyWater = baseline.hasNearbyWaterSurface;
        double waterDepth = baseline.waterDepthMeters;
        double fluidSurface = baseline.fluidSurfaceElevationMeters;
        float iceFraction = baseline.surfaceIceFraction;
        float freeboardDelta = baseline.seaIceFreeboardDeltaMeters;
        if (effectiveDepth > 1.0e-4) {
            hasWater = true;
            hasNearbyWater = true;
            waterDepth = effectiveDepth;
            fluidSurface = solidBed + effectiveDepth;
            if (blended.temperatureKelvin > 0.0f) {
                surfaceTemperatureKelvin =
                    surfaceTemperatureKelvin +
                    static_cast<float>(blendWeight) * (blended.temperatureKelvin - surfaceTemperatureKelvin);
            }
        } else if (hasWater && isDrainedWaterPatch) {
            hasWater = false;
            waterDepth = 0.0;
            iceFraction = 0.0f;
            freeboardDelta = 0.0f;
        }

        const bool emitFluid = hasWater & (waterDepth >= liquidWaterMinimumDepthMeters);
        const bool hasConsolidatedIce = emitFluid & (iceFraction >= surfaceConsolidatedSeaIceThreshold);
        const double activeFluidElevation = engine::branchlessMath::selectBranchlessDouble(
            hasConsolidatedIce, fluidSurface + freeboardDelta, fluidSurface);
        const double inactiveFluidElevation =
            engine::branchlessMath::selectBranchlessDouble(hasNearbyWater, fluidSurface, solidBed);
        const double storedFluidElevation =
            engine::branchlessMath::selectBranchlessDouble(emitFluid, activeFluidElevation, inactiveFluidElevation);
        columnFlags = engine::branchlessMath::conditionalBitOrUint32(
            columnFlags, engine::branchlessMath::anyConditionBranchless(hasWater, hasNearbyWater, emitFluid),
            sparseSdfColumnFlagHasWater);
        columnFlags = engine::branchlessMath::conditionalBitOrUint32(columnFlags, hasConsolidatedIce,
                                                                     sparseSdfColumnFlagConsolidatedSeaIce);
        columnFlags = engine::branchlessMath::conditionalBitOrUint32(columnFlags, emitFluid,
                                                                     sparseSdfColumnFlagHasActiveFluidSurface);
        columnFlags = engine::branchlessMath::conditionalBitOrUint32(columnFlags, emitFluid & hasConsolidatedIce,
                                                                     sparseSdfColumnFlagIsOpaqueFluid);
        const float clipmapSurface = engine::branchlessMath::selectBranchlessFloat(
            hasConsolidatedIce,
            static_cast<float>(engine::branchlessMath::maximumBranchlessDouble(solidBed, storedFluidElevation)),
            baseline.solidBedElevationMeters);
        const float clipmapSkin = engine::branchlessMath::maximumBranchlessFloat(
            surfaceTemperatureKelvin,
            engine::branchlessMath::selectBranchlessFloat(emitFluid, surfaceTemperatureKelvin, 0.0f));

        cellInOut.elevationAndWater.z = static_cast<float>(storedFluidElevation);
        cellInOut.tectonicAndClimate.z = surfaceTemperatureKelvin;
        cellInOut.fluidOpticsAndVelocity = {pureLiquidWaterOpticalAbsorptionRgb.x,
                                            pureLiquidWaterOpticalAbsorptionRgb.y,
                                            pureLiquidWaterOpticalAbsorptionRgb.z, flowSpeed};
        cellInOut.fluidWaveAndFlow.x = emitFluid ? (baseline.oceanSignificantWaveHeightMeters * waveExposure) : 0.0f;
        cellInOut.waterDepthMeters = emitFluid ? static_cast<float>(waterDepth) : 0.0f;
        cellInOut.fluidTemperatureKelvin = surfaceTemperatureKelvin;
        cellInOut.packedFluidChannels = detail::packUnorm8x4FluidChannels(
            0.0f, emitFluid ? iceFraction : 0.0f, emitFluid ? breakingFoam : 0.0f, emitFluid ? 1.0f : 0.0f);
        cellInOut.packedMetadata = preservedLowMetadata | ((columnFlags & sparseSdfColumnFlagsBitMask) << 24U);
        cellInOut.clipmapSurfaceElevationMeters = clipmapSurface;
        cellInOut.clipmapSkinTemperatureKelvin = clipmapSkin;
        return std::abs(cellInOut.clipmapSurfaceElevationMeters - previousClipmapSurface) > 1.0e-3f;
    }

    const double baseMacro = static_cast<double>(baseline.baseMacroElevationMeters);
    const double updatedMacroElevation = baseMacro + blendWeight * (patchElevationMeters - baseMacro);
    const double elevationShift = updatedMacroElevation - baseMacro;
    const double updatedSolidBed = static_cast<double>(baseline.solidBedElevationMeters) + elevationShift;

    const float targetTemperatureKelvin =
        blended.bulkTemperatureKelvin > 0.0f ? blended.bulkTemperatureKelvin : blended.temperatureKelvin;
    if (targetTemperatureKelvin > 0.0f) {
        surfaceTemperatureKelvin = surfaceTemperatureKelvin + static_cast<float>(blendWeight) *
                                                                  (targetTemperatureKelvin - surfaceTemperatureKelvin);
    }
    double liquidFraction = static_cast<double>(baseline.surfaceLiquidFraction);
    if (localFlow->liquidMassFraction.size() >= stride * stride && std::isfinite(blended.liquidMassFraction)) {
        const double targetLiquid = std::clamp(static_cast<double>(blended.liquidMassFraction), 0.0, 1.0);
        liquidFraction = std::clamp(liquidFraction + blendWeight * (targetLiquid - liquidFraction), 0.0, 1.0);
    }

    // Ambient MoltenSilicateOcean columns shade crust plates + rifts via UnifiedArchetypeMagmaShading without Channel 4
    // overlap; reserve GpuOpaqueFluid strictly for active !ambientOnly local-flow melt sheets rising above solid land.
    const bool hasActiveMeltOverSolidLand =
        !baseline.isMolten && blended.mobileDepthMeters > 0.05f &&
        (liquidFraction > moltenSilicateMinimumLiquidFraction ||
         static_cast<double>(surfaceTemperatureKelvin) >= silicateSolidusTemperatureKelvin);
    const double resolvedSolidBedMeters =
        hasActiveMeltOverSolidLand
            ? std::min(updatedSolidBed,
                       updatedMacroElevation - blendWeight * static_cast<double>(blended.mobileDepthMeters))
            : updatedSolidBed;
    const double referenceCrustDepth =
        std::clamp(static_cast<double>(baseline.crustalTotalThicknessMeters), moltenMinimumCrustReferenceMeters,
                   moltenMaximumFluidDepthReferenceMeters);
    const double effectiveMeltFraction =
        hasActiveMeltOverSolidLand
            ? std::clamp(
                  std::max(liquidFraction, engine::terrainArchetypes::detail::evaluateHermiteSmoothStep(
                                               silicateSolidusTemperatureKelvin, silicateLiquidusTemperatureKelvin,
                                               static_cast<double>(surfaceTemperatureKelvin))),
                  0.0, 1.0)
            : 0.0;
    const bool isOpaqueMelt = effectiveMeltFraction > static_cast<double>(detail::opaqueMeltFractionThreshold);
    const bool emitMeltFluid =
        hasActiveMeltOverSolidLand && (!isOpaqueMelt || updatedMacroElevation > resolvedSolidBedMeters + 0.05);
    const double meltDepth =
        emitMeltFluid ? std::max(moltenMinimumFluidDepthMeters, effectiveMeltFraction * referenceCrustDepth) : 0.0;
    const float coolingCrustSkin = static_cast<float>((baseline.packedFluidChannels >> 16U) & 0xFFU) * (1.0f / 255.0f);

    columnFlags = engine::branchlessMath::conditionalBitOrUint32(columnFlags, emitMeltFluid,
                                                                 sparseSdfColumnFlagHasActiveFluidSurface);
    columnFlags = engine::branchlessMath::conditionalBitOrUint32(columnFlags, emitMeltFluid & isOpaqueMelt,
                                                                 sparseSdfColumnFlagIsOpaqueFluid);
    const float clipmapSurface = engine::branchlessMath::selectBranchlessFloat(
        emitMeltFluid & isOpaqueMelt,
        static_cast<float>(
            engine::branchlessMath::maximumBranchlessDouble(resolvedSolidBedMeters, updatedMacroElevation)),
        static_cast<float>(resolvedSolidBedMeters));

    cellInOut.elevationAndWater.x = static_cast<float>(resolvedSolidBedMeters);
    cellInOut.elevationAndWater.y = static_cast<float>(updatedMacroElevation);
    cellInOut.elevationAndWater.z =
        static_cast<float>((emitMeltFluid || baseline.isMolten) ? updatedMacroElevation : resolvedSolidBedMeters);
    cellInOut.tectonicAndClimate.z = surfaceTemperatureKelvin;
    cellInOut.fluidOpticsAndVelocity = {moltenSilicateOpticalAbsorptionRgb.x, moltenSilicateOpticalAbsorptionRgb.y,
                                        moltenSilicateOpticalAbsorptionRgb.z, flowSpeed};
    cellInOut.waterDepthMeters = static_cast<float>(meltDepth);
    cellInOut.fluidTemperatureKelvin = surfaceTemperatureKelvin;
    cellInOut.packedFluidChannels =
        detail::packUnorm8x4FluidChannels(emitMeltFluid ? static_cast<float>(effectiveMeltFraction) : 0.0f, 0.0f,
                                          emitMeltFluid ? coolingCrustSkin : 0.0f, emitMeltFluid ? 1.0f : 0.0f);
    cellInOut.packedMetadata = preservedLowMetadata | ((columnFlags & sparseSdfColumnFlagsBitMask) << 24U);
    cellInOut.clipmapSurfaceElevationMeters = clipmapSurface;
    cellInOut.clipmapSkinTemperatureKelvin = surfaceTemperatureKelvin;
    return didFluidPatchMutateSolidOrThermalState(cellInOut, previousSolidBed, previousClipmapSurface,
                                                  previousClipmapSkin);
}

} // namespace derivean::terrain::sparseSdf
