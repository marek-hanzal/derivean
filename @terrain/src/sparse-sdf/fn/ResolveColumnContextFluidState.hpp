#pragma once

#include "branchless-math/fn/BranchlessBitMath.hpp"
#include "branchless-math/fn/BranchlessSelection.hpp"
#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "sparse-sdf/fn/PackColumnContextFluidChannels.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/constant/SurfaceMatterClassConstants.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/schema/ArchetypeFluidSample.hpp"
#include "terrain-archetypes/schema/PreparedGeologicalColumnStack.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::terrain::sparseSdf::detail {

struct ResolvedColumnContextFluidState {
    double storedFluidSurfaceElevationMeters = 0.0;
    double resolvedFluidDepthMeters = 0.0;
    glm::vec3 fluidOpticalAbsorption = engine::terrainArchetypes::pureLiquidWaterOpticalAbsorptionRgb;
    float fluidDirectionEast = 1.0f;
    float fluidDirectionSouth = 0.0f;
    float oceanWaveHeightMeters = 0.0f;
    float oceanWavePeriodSeconds = 0.0f;
    float fluidFlowSpeed = 0.0f;
    float fluidTemperatureKelvin = 288.15f;
    float clipmapSurfaceElevationMeters = 0.0f;
    float clipmapSkinTemperatureKelvin = 288.15f;
    std::uint32_t packedFluidChannels = 0U;
    std::uint32_t columnFlags = 0U;
    bool emitActiveFluidSurface = false;
};

[[nodiscard]] inline ResolvedColumnContextFluidState resolveColumnContextFluidState(
    const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::terrainArchetypes::WorldArchetypeContext& context,
    const engine::terrainArchetypes::PreparedGeologicalColumnStack& stack,
    const engine::terrainArchetypes::ArchetypeFluidSample& fluidSample, double solidBedMeters, bool isMolten) noexcept {
    using namespace engine::terrainArchetypes;
    const bool isOpaqueMeltFluid = fluidSample.fluidMeltFraction > opaqueMeltFractionThreshold;
    const bool hasConsolidatedSeaIce = engine::branchlessMath::allConditionsBranchless(
        !isOpaqueMeltFluid, context.hasWater,
        engine::branchlessMath::maximumBranchlessFloat(fluidSample.surfaceIceCoverFraction,
                                                       static_cast<float>(context.surfaceIceFraction)) >=
            engine::surfaceExplorer::surfaceConsolidatedSeaIceThreshold);
    const double waterSurfaceWithIceMeters = engine::branchlessMath::selectBranchlessDouble(
        hasConsolidatedSeaIce,
        context.waterSurfaceReferenceElevationMeters +
            engine::branchlessMath::maximumBranchlessDouble(0.0, context.seaIceFreeboardDeltaMeters),
        context.waterSurfaceReferenceElevationMeters);
    const double fallbackFluidElevationMeters = engine::branchlessMath::selectBranchlessDouble(
        engine::branchlessMath::isFiniteDoubleBranchless(fluidSample.fluidSurfaceElevationMeters),
        fluidSample.fluidSurfaceElevationMeters, solidBedMeters);
    const double resolvedFluidElevationMeters = engine::branchlessMath::selectBranchlessDouble(
        engine::branchlessMath::allConditionsBranchless(
            !isOpaqueMeltFluid, context.hasWater,
            engine::branchlessMath::isFiniteDoubleBranchless(context.waterSurfaceReferenceElevationMeters)),
        waterSurfaceWithIceMeters, fallbackFluidElevationMeters);
    const double resolvedFluidDepthMeters = engine::branchlessMath::selectBranchlessDouble(
        engine::branchlessMath::allConditionsBranchless(!isOpaqueMeltFluid, context.hasWater,
                                                        context.waterDepthMeters > 0.0),
        context.waterDepthMeters, engine::branchlessMath::maximumBranchlessDouble(0.0, fluidSample.fluidDepthMeters));
    // Ambient MoltenSilicateOcean columns are shaded continuously across 0..524 km on Band A SDF + Band B/C GPU
    // Terrain Meshlets via UnifiedArchetypeMagmaShading, so never emit overlapping Channel 4 GpuOpaqueFluid for them.
    const bool emitActiveFluidSurface =
        engine::branchlessMath::allConditionsBranchless(fluidSample.hasFluid, !isMolten, !isOpaqueMeltFluid);
    const bool isOpaqueFluid = emitActiveFluidSurface & hasConsolidatedSeaIce;
    const bool isTerrestrialFluid = engine::branchlessMath::allConditionsBranchless(
        !isOpaqueMeltFluid, !context.hasWater,
        engine::branchlessMath::anyConditionBranchless(
            emitActiveFluidSurface, (fluidSample.opticalAbsorptionRgb.r + fluidSample.opticalAbsorptionRgb.g +
                                     fluidSample.opticalAbsorptionRgb.b) > 1.0e-5f));

    ResolvedColumnContextFluidState state{};
    state.emitActiveFluidSurface = emitActiveFluidSurface;
    state.resolvedFluidDepthMeters = resolvedFluidDepthMeters;
    state.fluidFlowSpeed =
        engine::branchlessMath::maximumBranchlessFloat(0.0f, fluidSample.flowVelocityMetersPerSecond);
    state.fluidTemperatureKelvin = engine::branchlessMath::selectBranchlessFloat(
        fluidSample.fluidTemperatureKelvin > 1.0f, fluidSample.fluidTemperatureKelvin, stack.surfaceTemperatureKelvin);
    const double moltenOrBedElevationMeters = engine::branchlessMath::selectBranchlessDouble(
        engine::branchlessMath::allConditionsBranchless(
            fluidSample.hasFluid, isMolten,
            engine::branchlessMath::isFiniteDoubleBranchless(resolvedFluidElevationMeters)),
        resolvedFluidElevationMeters, solidBedMeters);
    state.storedFluidSurfaceElevationMeters = engine::branchlessMath::selectBranchlessDouble(
        context.hasNearbyWaterSurface &
            engine::branchlessMath::isFiniteDoubleBranchless(context.waterSurfaceReferenceElevationMeters),
        context.waterSurfaceReferenceElevationMeters, moltenOrBedElevationMeters);

    float fluidCoolingOrAeration = 0.0f;
    if (emitActiveFluidSurface) {
        state.storedFluidSurfaceElevationMeters = resolvedFluidElevationMeters;
        state.fluidOpticalAbsorption = fluidSample.opticalAbsorptionRgb;
        if (!isOpaqueMeltFluid && context.hasWater) {
            state.oceanWaveHeightMeters = std::max(0.0f, context.oceanSignificantWaveHeightMeters) *
                                          std::clamp(context.liveWaveExposureFraction, 0.0f, 1.0f);
            state.oceanWavePeriodSeconds = std::max(0.0f, context.oceanPeakWavePeriodSeconds);
            fluidCoolingOrAeration = std::clamp(context.liveBreakingFoamFraction, 0.0f, 1.0f);
            projectWorldDirectionToChart(glm::dvec3{context.oceanDominantWaveDirectionUnit.coordinateX,
                                                    context.oceanDominantWaveDirectionUnit.coordinateY,
                                                    context.oceanDominantWaveDirectionUnit.coordinateZ},
                                         explorer, state.fluidDirectionEast, state.fluidDirectionSouth);
        } else if (isOpaqueMeltFluid) {
            fluidCoolingOrAeration = std::clamp(fluidSample.coolingCrustSkinFraction, 0.0f, 1.0f);
        } else {
            fluidCoolingOrAeration = std::clamp(fluidSample.aerationFraction, 0.0f, 1.0f);
            projectWorldDirectionToChart(glm::dvec3{fluidSample.flowDirectionWorldUnit.x,
                                                    fluidSample.flowDirectionWorldUnit.y,
                                                    fluidSample.flowDirectionWorldUnit.z},
                                         explorer, state.fluidDirectionEast, state.fluidDirectionSouth);
        }
    } else if (isTerrestrialFluid && std::isfinite(fluidSample.fluidSurfaceElevationMeters)) {
        state.storedFluidSurfaceElevationMeters = std::min(fluidSample.fluidSurfaceElevationMeters, solidBedMeters);
        state.fluidOpticalAbsorption = fluidSample.opticalAbsorptionRgb;
        fluidCoolingOrAeration = std::clamp(fluidSample.aerationFraction, 0.0f, 1.0f);
        projectWorldDirectionToChart(glm::dvec3{fluidSample.flowDirectionWorldUnit.x,
                                                fluidSample.flowDirectionWorldUnit.y,
                                                fluidSample.flowDirectionWorldUnit.z},
                                     explorer, state.fluidDirectionEast, state.fluidDirectionSouth);
    }

    // Translucent water is optically transparent to sunlight and must never be baked as an opaque horizon-shadow
    // occluder above submerged seabeds; only opaque fluid surfaces (molten crust / consolidated ice) raise the lid.
    state.clipmapSurfaceElevationMeters = engine::branchlessMath::selectBranchlessFloat(
        isOpaqueFluid,
        static_cast<float>(
            engine::branchlessMath::maximumBranchlessDouble(solidBedMeters, resolvedFluidElevationMeters)),
        static_cast<float>(solidBedMeters));
    state.clipmapSkinTemperatureKelvin = engine::branchlessMath::maximumBranchlessFloat(
        stack.surfaceTemperatureKelvin,
        engine::branchlessMath::selectBranchlessFloat(emitActiveFluidSurface, state.fluidTemperatureKelvin, 0.0f));

    std::uint32_t assembledColumnFlags = 0U;
    assembledColumnFlags = engine::branchlessMath::conditionalBitOrUint32(
        assembledColumnFlags,
        engine::branchlessMath::anyConditionBranchless(context.hasWater, context.hasNearbyWaterSurface,
                                                       emitActiveFluidSurface & (!isOpaqueMeltFluid)),
        sparseSdfColumnFlagHasWater);
    assembledColumnFlags =
        engine::branchlessMath::conditionalBitOrUint32(assembledColumnFlags, isMolten, sparseSdfColumnFlagMoltenPlate);
    assembledColumnFlags = engine::branchlessMath::conditionalBitOrUint32(assembledColumnFlags, hasConsolidatedSeaIce,
                                                                          sparseSdfColumnFlagConsolidatedSeaIce);
    assembledColumnFlags = engine::branchlessMath::conditionalBitOrUint32(
        assembledColumnFlags, context.hasLiveDepositedMaterialOverride, sparseSdfColumnFlagLiveDepositedOverride);
    assembledColumnFlags = engine::branchlessMath::conditionalBitOrUint32(assembledColumnFlags, emitActiveFluidSurface,
                                                                          sparseSdfColumnFlagHasActiveFluidSurface);
    assembledColumnFlags = engine::branchlessMath::conditionalBitOrUint32(assembledColumnFlags, isOpaqueFluid,
                                                                          sparseSdfColumnFlagIsOpaqueFluid);
    assembledColumnFlags = engine::branchlessMath::conditionalBitOrUint32(assembledColumnFlags, isTerrestrialFluid,
                                                                          sparseSdfColumnFlagIsTerrestrialFluid);
    state.columnFlags = assembledColumnFlags & sparseSdfColumnFlagsBitMask;

    const float fluidIceCover = engine::branchlessMath::selectBranchlessFloat(
        emitActiveFluidSurface,
        engine::branchlessMath::clampBranchlessFloat(
            engine::branchlessMath::maximumBranchlessFloat(fluidSample.surfaceIceCoverFraction,
                                                           static_cast<float>(context.surfaceIceFraction)),
            0.0f, 1.0f),
        0.0f);
    state.packedFluidChannels = packUnorm8x4FluidChannels(
        engine::branchlessMath::selectBranchlessFloat(emitActiveFluidSurface, fluidSample.fluidMeltFraction, 0.0f),
        fluidIceCover, fluidCoolingOrAeration,
        engine::branchlessMath::selectBranchlessFloat(emitActiveFluidSurface, 1.0f, 0.0f));
    return state;
}

} // namespace derivean::terrain::sparseSdf::detail
