#pragma once

#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/fn/InternalLocalFlowBilinearStencil.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes::detail {

inline void applyDirectLocalSurfaceFlowDeltas(const surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow,
                                              glm::dvec3 surfaceDirectionUnit, double& solidElevationMetersInOut,
                                              WorldArchetypeContext& contextInOut) noexcept {
    if (localFlow.useUniformAmbientShaderCooling) {
        contextInOut.surfaceTemperatureKelvin = static_cast<double>(
            surfaceExplorer::evaluateAmbientQuiescentSkinTemperatureKelvin(
                localFlow, static_cast<float>(contextInOut.surfaceTemperatureKelvin)));
    }
    if (localFlow.ambientOnly) {
        return;
    }
    surfaceExplorer::detail::LocalFlowBilinearCellStencil stencil{};
    if (!surfaceExplorer::detail::resolveLocalFlowBilinearCellStencil(localFlow, surfaceDirectionUnit, stencil)) {
        return;
    }

    const std::size_t stride = stencil.stride;
    double patchElevationMeters = 0.0;
    const surfaceExplorer::BlendedShorelineOverlayAttributes blended = surfaceExplorer::sampleLocalFlowGridAttributes(
        localFlow, stencil.firstRowIndex * stride + stencil.firstColumnIndex,
        stencil.firstRowIndex * stride + stencil.secondColumnIndex,
        stencil.secondRowIndex * stride + stencil.firstColumnIndex,
        stencil.secondRowIndex * stride + stencil.secondColumnIndex, stencil.weightEast, stencil.weightSouth,
        patchElevationMeters);

    const double radialClearance = localFlow.halfExtentMeters - stencil.radialDistanceMeters;
    double radialBlendWeight = 1.0;
    if (localFlow.edgeBlendMarginMeters > 0.0 && radialClearance < localFlow.edgeBlendMarginMeters) {
        const double normalized = std::clamp(radialClearance / localFlow.edgeBlendMarginMeters, 0.0, 1.0);
        radialBlendWeight =
            normalized * normalized * normalized * (10.0 - 15.0 * normalized + 6.0 * normalized * normalized);
    }
    const double blendWeight =
        surfaceExplorer::resolveLocalFlowOverlayBlendWeight(localFlow, blended, radialBlendWeight);
    if (!(blendWeight > 0.0)) {
        return;
    }

    const double velocityEast = static_cast<double>(
        surfaceExplorer::resolveBlendedSurfaceFlowVelocityComponentMetersPerSecond(
            blendWeight, blended.surfaceVelocityEastMetersPerSecond));
    const double velocitySouth = static_cast<double>(
        surfaceExplorer::resolveBlendedSurfaceFlowVelocityComponentMetersPerSecond(
            blendWeight, blended.surfaceVelocitySouthMetersPerSecond));
    contextInOut.liveFlowVelocityMetersPerSecond =
        std::max(contextInOut.liveFlowVelocityMetersPerSecond, std::hypot(velocityEast, velocitySouth));

    if (localFlow.fluidKind == surfaceExplorer::SurfaceFlowFluidKind::Water) {
        const bool isDrainedWaterPatch =
            localFlow.mobileDepthMeters.size() >= stride * stride && !(blended.mobileDepthMeters > 0.0f);
        const double baseSurfaceMeters =
            contextInOut.hasWater ? contextInOut.waterSurfaceReferenceElevationMeters : solidElevationMetersInOut;
        const double effectivePatchElevationMeters =
            isDrainedWaterPatch ? std::min(patchElevationMeters, baseSurfaceMeters) : patchElevationMeters;
        const double blendedWaterElevationMeters =
            baseSurfaceMeters + blendWeight * (effectivePatchElevationMeters - baseSurfaceMeters);
        const double rawDynamicDepthMeters = std::max(0.0, blendedWaterElevationMeters - solidElevationMetersInOut);
        const double effectiveDepthMeters =
            contextInOut.hasWater
                ? rawDynamicDepthMeters
                : std::min(static_cast<double>(std::max(0.0f, blended.mobileDepthMeters)), rawDynamicDepthMeters);
        if (effectiveDepthMeters > 1.0e-4) {
            contextInOut.hasWater = true;
            contextInOut.hasNearbyWaterSurface = true;
            contextInOut.waterDepthMeters = effectiveDepthMeters;
            contextInOut.waterSurfaceReferenceElevationMeters = solidElevationMetersInOut + effectiveDepthMeters;
            if (blended.temperatureKelvin > 0.0f) {
                contextInOut.surfaceTemperatureKelvin =
                    contextInOut.surfaceTemperatureKelvin +
                    blendWeight * (static_cast<double>(blended.temperatureKelvin) -
                                   contextInOut.surfaceTemperatureKelvin);
            }
        } else if (contextInOut.hasWater && isDrainedWaterPatch) {
            contextInOut.hasWater = false;
            contextInOut.waterDepthMeters = 0.0;
            contextInOut.surfaceIceFraction = 0.0;
            contextInOut.seaIceBlendWeight = 0.0f;
            contextInOut.seaIceFreeboardDeltaMeters = 0.0;
        }
        return;
    }

    // Active DayTime silicate melt / lava SWE patch delta (raw elevation, bulk temperature, melt fraction).
    solidElevationMetersInOut =
        solidElevationMetersInOut + blendWeight * (patchElevationMeters - solidElevationMetersInOut);
    const double targetTemperatureKelvin =
        blended.bulkTemperatureKelvin > 0.0f ? static_cast<double>(blended.bulkTemperatureKelvin)
                                             : static_cast<double>(blended.temperatureKelvin);
    if (targetTemperatureKelvin > 0.0) {
        contextInOut.surfaceTemperatureKelvin =
            contextInOut.surfaceTemperatureKelvin +
            blendWeight * (targetTemperatureKelvin - contextInOut.surfaceTemperatureKelvin);
    }
    if (localFlow.liquidMassFraction.size() >= stride * stride && std::isfinite(blended.liquidMassFraction)) {
        const double targetLiquid = std::clamp(static_cast<double>(blended.liquidMassFraction), 0.0, 1.0);
        contextInOut.surfaceLiquidFraction = std::clamp(
            contextInOut.surfaceLiquidFraction + blendWeight * (targetLiquid - contextInOut.surfaceLiquidFraction), 0.0,
            1.0);
    }
    if (contextInOut.hasWater) {
        const double remainingWaterDepthMeters =
            contextInOut.waterSurfaceReferenceElevationMeters - solidElevationMetersInOut;
        if (remainingWaterDepthMeters > 1.0e-4) {
            contextInOut.waterDepthMeters = remainingWaterDepthMeters;
        } else {
            contextInOut.hasWater = false;
            contextInOut.waterDepthMeters = 0.0;
            contextInOut.surfaceIceFraction = 0.0;
            contextInOut.seaIceBlendWeight = 0.0f;
            contextInOut.seaIceFreeboardDeltaMeters = 0.0;
        }
    }
}

inline void applyDirectLiveSurfaceEditLedgers(const surfaceExplorer::SurfaceRelief& liveRelief,
                                              glm::dvec3 surfaceDirectionUnit, double& solidElevationMetersInOut,
                                              WorldArchetypeContext& contextInOut) noexcept {
    const bool hasLiveCraters = liveRelief.liveBolideCraters &&
                                surfaceBolides::hasActiveLiveBolideCraters(liveRelief.liveBolideCraters.get());
    const bool hasLiveSeismicEdits = liveRelief.liveSeismicEdits &&
                                     seismicMechanics::hasActiveLiveSeismicEdits(liveRelief.liveSeismicEdits.get());
    if (!hasLiveCraters && !hasLiveSeismicEdits) {
        return;
    }

    double editedElevationMeters = solidElevationMetersInOut;
    float editedTemperatureKelvin = static_cast<float>(contextInOut.surfaceTemperatureKelvin);
    glm::vec3 unusedAlbedoRgb = fallbackLinearAlbedoRgb;
    bool edited = false;

    if (hasLiveCraters &&
        surfaceBolides::applyLiveBolideCraterLedgerOverlay(*liveRelief.liveBolideCraters, surfaceDirectionUnit,
                                                           editedElevationMeters, editedTemperatureKelvin,
                                                           unusedAlbedoRgb, true, nullptr)) {
        edited = true;
    }
    if (hasLiveSeismicEdits &&
        seismicMechanics::applyLiveSeismicLedgerOverlay(*liveRelief.liveSeismicEdits, surfaceDirectionUnit,
                                                        editedElevationMeters, editedTemperatureKelvin, unusedAlbedoRgb,
                                                        true)) {
        edited = true;
    }
    if (!edited) {
        return;
    }

    solidElevationMetersInOut = editedElevationMeters;
    if (std::isfinite(editedTemperatureKelvin) && editedTemperatureKelvin > 0.0f) {
        contextInOut.surfaceTemperatureKelvin = static_cast<double>(editedTemperatureKelvin);
    }
    if (contextInOut.hasWater) {
        const double updatedWaterDepthMeters =
            contextInOut.waterSurfaceReferenceElevationMeters - solidElevationMetersInOut;
        if (updatedWaterDepthMeters > 0.0) {
            contextInOut.waterDepthMeters = updatedWaterDepthMeters;
            contextInOut.seaIceFreeboardDeltaMeters = 0.0;
            contextInOut.seaIceBlendWeight = 0.0f;
        } else {
            contextInOut.hasWater = false;
            contextInOut.waterDepthMeters = 0.0;
            contextInOut.surfaceIceFraction = 0.0;
            contextInOut.seaIceBlendWeight = 0.0f;
            contextInOut.seaIceFreeboardDeltaMeters = 0.0;
        }
    }
}

} // namespace derivean::engine::terrainArchetypes::detail
