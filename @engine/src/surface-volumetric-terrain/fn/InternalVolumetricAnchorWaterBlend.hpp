#pragma once

#include "math/fn/Smoothstep.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnContext.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

// Derives interpolated water, consolidated sea-ice, and shelf/abyssal depth consistently from all four bilinear anchor
// columns rather than copying from a single nearest anchor so dry coastal corners above water stay strictly dry and
// shelves < 64 m never trigger false abyssal depth compensation.
inline void blendAnchorWaterAndSeaIceState(const std::array<const VolumetricTerrainColumnContext*, 4U>& corners,
                                           const std::array<double, 4U>& weights,
                                           VolumetricTerrainColumnContext& outputInOut) noexcept {
    double wetWeightSum = 0.0;
    double weightedWaterSurfaceSum = 0.0;
    double weightedStillWaterReferenceSum = 0.0;
    double weightedSeaIceBlendSum = 0.0;
    double seaIceWeightSum = 0.0;
    double weightedSeaIceSurfaceSum = 0.0;
    double weightedSeabedWetnessSum = 0.0;
    double blendedTrueBedMeters = 0.0;
    double blendedAbyssalClampExcessMeters = 0.0;

    for (std::size_t cornerIndex = 0U; cornerIndex < 4U; ++cornerIndex) {
        const VolumetricTerrainColumnContext& corner = *corners[cornerIndex];
        const double weight = weights[cornerIndex];
        const bool cornerHasWater = corner.hasWater && std::isfinite(corner.waterSurfaceElevationMeters);
        const double cornerTrueBedMeters =
            cornerHasWater ? (corner.waterSurfaceElevationMeters - std::max(0.0, corner.waterDepthMeters))
                           : corner.solidBedElevationMeters;
        blendedTrueBedMeters += weight * cornerTrueBedMeters;
        if (!cornerHasWater) {
            continue;
        }
        wetWeightSum += weight;
        weightedWaterSurfaceSum += weight * corner.waterSurfaceElevationMeters;
        const double cornerStillReferenceMeters = (std::isfinite(corner.stillWaterReferenceElevationMeters) &&
                                                   corner.stillWaterReferenceElevationMeters > -5.0e5)
                                                      ? corner.stillWaterReferenceElevationMeters
                                                      : corner.waterSurfaceElevationMeters;
        weightedStillWaterReferenceSum += weight * cornerStillReferenceMeters;
        weightedSeabedWetnessSum += weight * static_cast<double>(corner.seabedWetnessFraction);
        if (corner.consolidatedSeaIce) {
            weightedSeaIceBlendSum += weight * static_cast<double>(std::clamp(corner.seaIceBlendWeight, 0.0f, 1.0f));
            seaIceWeightSum += weight;
            weightedSeaIceSurfaceSum += weight * corner.solidBedElevationMeters;
        } else {
            blendedAbyssalClampExcessMeters +=
                weight * std::max(0.0, corner.solidBedElevationMeters - cornerTrueBedMeters);
        }
    }

    const auto clearDryWaterState = [](VolumetricTerrainColumnContext& contextOut) noexcept {
        contextOut.hasWater = false;
        contextOut.consolidatedSeaIce = false;
        contextOut.seaIceBlendWeight = 0.0f;
        contextOut.stillWaterReferenceElevationMeters = -1.0e6;
        contextOut.waterSurfaceElevationMeters = -1.0e6;
        contextOut.waterDepthMeters = 0.0;
        contextOut.seabedWetnessFraction = 0.0f;
    };
    if (!(wetWeightSum > 1.0e-9)) {
        clearDryWaterState(outputInOut);
        return;
    }

    const double waterSurfaceMeters = weightedWaterSurfaceSum / wetWeightSum;
    const double stillWaterReferenceMeters = weightedStillWaterReferenceSum / wetWeightSum;
    const float blendedSeaIceBlendWeight = static_cast<float>(std::clamp(weightedSeaIceBlendSum, 0.0, 1.0));
    const double seaIceSurfaceMeters =
        seaIceWeightSum > 1.0e-9 ? (weightedSeaIceSurfaceSum / seaIceWeightSum) : waterSurfaceMeters;
    const float averagedSeabedWetness =
        static_cast<float>(std::clamp(weightedSeabedWetnessSum / wetWeightSum, 0.0, 1.0));
    const bool isConsolidatedSeaIce = seaIceWeightSum > 1.0e-9 &&
                                      blendedSeaIceBlendWeight >= volumetricConsolidatedSeaIceThreshold &&
                                      outputInOut.solidBedElevationMeters >= waterSurfaceMeters - 1.0e-3 &&
                                      outputInOut.solidBedElevationMeters <= seaIceSurfaceMeters + 1.0e-3 &&
                                      blendedTrueBedMeters < waterSurfaceMeters;
    if (isConsolidatedSeaIce) {
        outputInOut.hasWater = true;
        outputInOut.consolidatedSeaIce = true;
        outputInOut.seaIceBlendWeight = blendedSeaIceBlendWeight;
        outputInOut.stillWaterReferenceElevationMeters = stillWaterReferenceMeters;
        outputInOut.waterSurfaceElevationMeters = waterSurfaceMeters;
        outputInOut.waterDepthMeters = std::max(0.0, waterSurfaceMeters - blendedTrueBedMeters);
        outputInOut.seabedWetnessFraction = averagedSeabedWetness;
    } else if (outputInOut.solidBedElevationMeters < waterSurfaceMeters) {
        const double geometricDepthMeters = std::max(0.0, waterSurfaceMeters - outputInOut.solidBedElevationMeters);
        const double abyssalExcessWeight =
            simulation::math::evaluateSmoothStep(volumetricAbyssalSeabedBlendStartDepthMeters,
                                                 volumetricOpaqueSeabedMaximumDepthMeters - 4.0, geometricDepthMeters);
        outputInOut.hasWater = true;
        outputInOut.consolidatedSeaIce = false;
        outputInOut.seaIceBlendWeight = 0.0f;
        outputInOut.stillWaterReferenceElevationMeters = stillWaterReferenceMeters;
        outputInOut.waterSurfaceElevationMeters = waterSurfaceMeters;
        outputInOut.waterDepthMeters = geometricDepthMeters + abyssalExcessWeight * blendedAbyssalClampExcessMeters;
        outputInOut.seabedWetnessFraction = averagedSeabedWetness;
    } else {
        clearDryWaterState(outputInOut);
    }
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
