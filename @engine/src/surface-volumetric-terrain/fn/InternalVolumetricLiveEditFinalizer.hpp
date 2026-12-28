#pragma once

#include "math/fn/Smoothstep.hpp"
#include "surface-relief/fn/ApplyLiveSurfaceEditLedgers.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "surface-relief/fn/InternalGeologicalLayerStack.hpp"
#include "surface-relief/fn/SurfaceOpticalPropertiesHelpers.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnContext.hpp"

#include <algorithm>
#include <cmath>
#include <glm/common.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

inline void applySubmergedSeabedWetnessAndAbyssalAlbedo(VolumetricTerrainColumnContext& contextInOut,
                                                        float previousSeabedWetnessFraction,
                                                        const glm::vec3& dryBedAlbedoRgb) noexcept {
    const float depthWetnessFraction =
        static_cast<float>(simulation::math::evaluateSmoothStep(0.0, 0.05, contextInOut.waterDepthMeters));
    contextInOut.seabedWetnessFraction =
        std::clamp(std::max(previousSeabedWetnessFraction, depthWetnessFraction), 0.0f, 1.0f);
    const glm::vec3 wettedAlbedoRgb = surfaceExplorer::evaluateLeknerDorfWetRockAlbedoRgb(
        dryBedAlbedoRgb, static_cast<double>(contextInOut.seabedWetnessFraction));
    const float abyssalBlendWeight = static_cast<float>(
        simulation::math::evaluateSmoothStep(volumetricAbyssalSeabedBlendStartDepthMeters,
                                             volumetricOpaqueSeabedMaximumDepthMeters, contextInOut.waterDepthMeters));
    contextInOut.matteAlbedoRgb = glm::mix(wettedAlbedoRgb, volumetricDeepOceanAbyssalScatterRgb, abyssalBlendWeight);
}

inline void finalizeLiveEditedVolumetricColumn(VolumetricTerrainColumnContext& contextInOut,
                                               double previousSolidBedElevationMeters,
                                               double preEditTrueBedElevationMeters,
                                               const glm::vec3& preservedDryBedAlbedoRgb, bool hasPreservedDryBedAlbedo,
                                               const glm::vec3& editedAlbedoRgb) noexcept {
    const bool hadWaterSurface = contextInOut.hasWater && std::isfinite(contextInOut.waterSurfaceElevationMeters);
    const bool wasConsolidatedSeaIce = hadWaterSurface && contextInOut.consolidatedSeaIce;
    const bool wasOpenWater = hadWaterSurface && !wasConsolidatedSeaIce;
    const double preservedWaterSurfaceMeters = contextInOut.waterSurfaceElevationMeters;
    const double preservedStillWaterReferenceMeters =
        (hadWaterSurface && std::isfinite(contextInOut.stillWaterReferenceElevationMeters) &&
         contextInOut.stillWaterReferenceElevationMeters > -5.0e5)
            ? contextInOut.stillWaterReferenceElevationMeters
            : preservedWaterSurfaceMeters;
    const double previousWaterDepthMeters = contextInOut.waterDepthMeters;
    const float previousSeabedWetnessFraction = contextInOut.seabedWetnessFraction;
    const float preservedSeaIceBlendWeight =
        wasConsolidatedSeaIce
            ? std::clamp(std::max(contextInOut.seaIceBlendWeight, volumetricConsolidatedSeaIceThreshold), 0.0f, 1.0f)
            : 0.0f;

    contextInOut.overriddenByLiveSurfaceEdit = true;
    contextInOut.hasAuthoritativeMoltenSurface = false;
    contextInOut.soilThicknessMeters = 0.0;
    contextInOut.snowBlanketThicknessMeters = 0.0;
    contextInOut.glacialBlueIceThicknessMeters = 0.0;

    if (hadWaterSurface && contextInOut.solidBedElevationMeters < preservedWaterSurfaceMeters) {
        contextInOut.consolidatedSeaIce = false;
        contextInOut.seaIceBlendWeight = 0.0f;
        contextInOut.hasWater = true;
        contextInOut.stillWaterReferenceElevationMeters = preservedStillWaterReferenceMeters;
        contextInOut.waterSurfaceElevationMeters = preservedWaterSurfaceMeters;
        const double updatedTrueBedElevationMeters =
            wasConsolidatedSeaIce ? std::min(preEditTrueBedElevationMeters, contextInOut.solidBedElevationMeters)
                                  : contextInOut.solidBedElevationMeters;
        if (wasConsolidatedSeaIce) {
            contextInOut.solidBedElevationMeters = clampVolumetricSubmergedBedElevationMeters(
                updatedTrueBedElevationMeters, preservedStillWaterReferenceMeters, preservedWaterSurfaceMeters);
        }
        const double geometricDepthMeters = std::max(0.0, preservedWaterSurfaceMeters - updatedTrueBedElevationMeters);
        double updatedDepthMeters = geometricDepthMeters;
        if (wasOpenWater) {
            const double previousGeometricDepthMeters =
                std::max(0.0, preservedWaterSurfaceMeters - previousSolidBedElevationMeters);
            if (previousWaterDepthMeters > previousGeometricDepthMeters + 1.0e-3) {
                const double elevationDeltaMeters =
                    contextInOut.solidBedElevationMeters - previousSolidBedElevationMeters;
                updatedDepthMeters = std::max(geometricDepthMeters, previousWaterDepthMeters - elevationDeltaMeters);
            }
        }
        contextInOut.waterDepthMeters = std::max(0.0, updatedDepthMeters);
        const glm::vec3 updatedDryBedAlbedoRgb =
            (wasConsolidatedSeaIce && hasPreservedDryBedAlbedo) ? preservedDryBedAlbedoRgb : editedAlbedoRgb;
        contextInOut.dryBedAlbedoRgb = updatedDryBedAlbedoRgb;
        applySubmergedSeabedWetnessAndAbyssalAlbedo(contextInOut, previousSeabedWetnessFraction,
                                                    updatedDryBedAlbedoRgb);
        contextInOut.opticalProperties = surfaceExplorer::applyVolcanicOverlaySurfaceOpticalProperties(
            contextInOut.opticalProperties, 1.0f, contextInOut.surfaceTemperatureKelvin);
        surfaceExplorer::applyCoastalSwashSurfaceOpticalProperties(
            contextInOut.opticalProperties, static_cast<double>(contextInOut.seabedWetnessFraction));
        contextInOut.opticalProperties = surfaceExplorer::sanitizeSurfaceOpticalProperties(
            contextInOut.opticalProperties, contextInOut.surfaceTemperatureKelvin);
        contextInOut.layerStack = surfaceExplorer::applyVolcanicOverlayToSurfaceMaterialLayerStack(
            contextInOut.layerStack, contextInOut.matteAlbedoRgb, 1.0f, contextInOut.surfaceTemperatureKelvin);
        contextInOut.layerStack.snowBlanketFraction = 0.0f;
        contextInOut.layerStack.glacialBlueIceFraction = 0.0f;
    } else if (wasConsolidatedSeaIce && preEditTrueBedElevationMeters < preservedWaterSurfaceMeters) {
        contextInOut.hasWater = true;
        contextInOut.consolidatedSeaIce = true;
        contextInOut.seaIceBlendWeight = preservedSeaIceBlendWeight;
        contextInOut.stillWaterReferenceElevationMeters = preservedStillWaterReferenceMeters;
        contextInOut.waterSurfaceElevationMeters = preservedWaterSurfaceMeters;
        contextInOut.waterDepthMeters = std::max(0.0, preservedWaterSurfaceMeters - preEditTrueBedElevationMeters);
        contextInOut.seabedWetnessFraction = previousSeabedWetnessFraction;
        if (hasPreservedDryBedAlbedo) {
            contextInOut.dryBedAlbedoRgb = preservedDryBedAlbedoRgb;
        }
        contextInOut.matteAlbedoRgb = editedAlbedoRgb;
        surfaceExplorer::applyRetainedFloatingSeaIceSurfaceOptics(
            editedAlbedoRgb, preservedSeaIceBlendWeight, contextInOut.surfaceTemperatureKelvin,
            contextInOut.opticalProperties, contextInOut.layerStack);
    } else {
        contextInOut.consolidatedSeaIce = false;
        contextInOut.seaIceBlendWeight = 0.0f;
        contextInOut.hasWater = false;
        contextInOut.waterDepthMeters = 0.0;
        contextInOut.stillWaterReferenceElevationMeters = -1.0e6;
        contextInOut.waterSurfaceElevationMeters = -1.0e6;
        contextInOut.seabedWetnessFraction = 0.0f;
        contextInOut.dryBedAlbedoRgb = editedAlbedoRgb;
        contextInOut.matteAlbedoRgb = editedAlbedoRgb;
        contextInOut.opticalProperties = surfaceExplorer::applyVolcanicOverlaySurfaceOpticalProperties(
            contextInOut.opticalProperties, 1.0f, contextInOut.surfaceTemperatureKelvin);
        contextInOut.layerStack = surfaceExplorer::applyVolcanicOverlayToSurfaceMaterialLayerStack(
            contextInOut.layerStack, contextInOut.matteAlbedoRgb, 1.0f, contextInOut.surfaceTemperatureKelvin);
    }
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
