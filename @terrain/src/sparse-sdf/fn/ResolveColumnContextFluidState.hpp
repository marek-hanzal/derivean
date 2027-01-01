#pragma once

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
    const bool hasConsolidatedSeaIce =
        !isOpaqueMeltFluid && context.hasWater &&
        std::max(fluidSample.surfaceIceCoverFraction, static_cast<float>(context.surfaceIceFraction)) >=
            engine::surfaceExplorer::surfaceConsolidatedSeaIceThreshold;
    const double resolvedFluidElevationMeters =
        (!isOpaqueMeltFluid && context.hasWater && std::isfinite(context.waterSurfaceReferenceElevationMeters))
            ? (hasConsolidatedSeaIce
                   ? (context.waterSurfaceReferenceElevationMeters + std::max(0.0, context.seaIceFreeboardDeltaMeters))
                   : context.waterSurfaceReferenceElevationMeters)
            : (std::isfinite(fluidSample.fluidSurfaceElevationMeters) ? fluidSample.fluidSurfaceElevationMeters
                                                                      : solidBedMeters);
    const double resolvedFluidDepthMeters = (!isOpaqueMeltFluid && context.hasWater && context.waterDepthMeters > 0.0)
                                                ? context.waterDepthMeters
                                                : std::max(0.0, fluidSample.fluidDepthMeters);
    // Ambient MoltenSilicateOcean columns are shaded continuously across 0..524 km on Band A SDF + Band B/C GPU
    // Terrain Meshlets via UnifiedArchetypeMagmaShading, so never emit overlapping Channel 4 GpuOpaqueFluid for them.
    const bool emitActiveFluidSurface = fluidSample.hasFluid && !isMolten && !isOpaqueMeltFluid;
    const bool isOpaqueFluid = emitActiveFluidSurface && hasConsolidatedSeaIce;
    const bool isTerrestrialFluid =
        !isOpaqueMeltFluid && !context.hasWater &&
        (emitActiveFluidSurface || (fluidSample.opticalAbsorptionRgb.r + fluidSample.opticalAbsorptionRgb.g +
                                    fluidSample.opticalAbsorptionRgb.b) > 1.0e-5f);

    ResolvedColumnContextFluidState state{};
    state.emitActiveFluidSurface = emitActiveFluidSurface;
    state.resolvedFluidDepthMeters = resolvedFluidDepthMeters;
    state.fluidFlowSpeed = std::max(0.0f, fluidSample.flowVelocityMetersPerSecond);
    state.fluidTemperatureKelvin =
        fluidSample.fluidTemperatureKelvin > 1.0f ? fluidSample.fluidTemperatureKelvin : stack.surfaceTemperatureKelvin;
    state.storedFluidSurfaceElevationMeters =
        (context.hasNearbyWaterSurface && std::isfinite(context.waterSurfaceReferenceElevationMeters))
            ? context.waterSurfaceReferenceElevationMeters
            : ((fluidSample.hasFluid && isMolten && std::isfinite(resolvedFluidElevationMeters))
                   ? resolvedFluidElevationMeters
                   : solidBedMeters);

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
    state.clipmapSurfaceElevationMeters =
        isOpaqueFluid ? static_cast<float>(std::max(solidBedMeters, resolvedFluidElevationMeters))
                      : static_cast<float>(solidBedMeters);
    state.clipmapSkinTemperatureKelvin =
        std::max(stack.surfaceTemperatureKelvin, emitActiveFluidSurface ? state.fluidTemperatureKelvin : 0.0f);

    if (context.hasWater || context.hasNearbyWaterSurface || (emitActiveFluidSurface && !isOpaqueMeltFluid)) {
        state.columnFlags |= sparseSdfColumnFlagHasWater;
    }
    if (isMolten) {
        state.columnFlags |= sparseSdfColumnFlagMoltenPlate;
    }
    if (hasConsolidatedSeaIce) {
        state.columnFlags |= sparseSdfColumnFlagConsolidatedSeaIce;
    }
    if (context.hasLiveDepositedMaterialOverride) {
        state.columnFlags |= sparseSdfColumnFlagLiveDepositedOverride;
    }
    if (emitActiveFluidSurface) {
        state.columnFlags |= sparseSdfColumnFlagHasActiveFluidSurface;
    }
    if (isOpaqueFluid) {
        state.columnFlags |= sparseSdfColumnFlagIsOpaqueFluid;
    }
    if (isTerrestrialFluid) {
        state.columnFlags |= sparseSdfColumnFlagIsTerrestrialFluid;
    }
    if (state.clipmapSkinTemperatureKelvin >= clipmapThermalEmissionThresholdKelvin) {
        state.columnFlags |= sparseSdfColumnFlagHasHighEmission;
    }

    const float fluidIceCover =
        emitActiveFluidSurface
            ? std::clamp(std::max(fluidSample.surfaceIceCoverFraction, static_cast<float>(context.surfaceIceFraction)),
                         0.0f, 1.0f)
            : 0.0f;
    state.packedFluidChannels =
        packUnorm8x4FluidChannels(emitActiveFluidSurface ? fluidSample.fluidMeltFraction : 0.0f, fluidIceCover,
                                  fluidCoolingOrAeration, emitActiveFluidSurface ? 1.0f : 0.0f);
    return state;
}

} // namespace derivean::terrain::sparseSdf::detail
