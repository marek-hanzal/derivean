#pragma once

#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalMicroClutterLattice.hpp"
#include "terrain-archetypes/schema/ArchetypeVolumeSample.hpp"
#include "terrain-archetypes/schema/RegionalArchetypeWeights.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes::detail {

struct DetachedClastCandidateProfile {
    std::uint16_t categoryCode = 0U;
    double densityWeight = 0.0;
    double minimumScaleMeters = microClutterMinimumScaleMeters;
    double maximumScaleMeters = microClutterMaximumScaleMeters;
    double scaleExponent = 1.4;
    glm::vec3 linearAlbedoRgb = fallbackLinearAlbedoRgb;
    float roughness = defaultSolidCrustRoughness;
    float minimumRoughness = 0.18f;
    float maximumRoughness = 0.96f;
    float temperatureKelvin = static_cast<float>(defaultSurfaceTemperatureKelvin);
    double normalAlignmentFraction = 0.60;
    double seatingEmbedFraction = 0.16;
};

[[nodiscard]] inline DetachedClastCandidateProfile evaluateMoltenOrOceanClastProfile(
    const WorldArchetypeContext& worldContext, const ArchetypeVolumeSample& volumeSample, double moltenWeight,
    double waterWeight, std::uint64_t variantHashBits) noexcept {
    if (moltenWeight >= waterWeight && moltenWeight > 0.05) {
        const double crustFactor = std::clamp(static_cast<double>(volumeSample.moltenCrustWeight) * 1.5, 0.25, 1.0);
        return DetachedClastCandidateProfile{
            .categoryCode = microClutterCategoryChilledCrustBlock,
            .densityWeight = std::clamp(moltenWeight * crustFactor, 0.0, 1.0),
            .minimumScaleMeters = 0.24,
            .maximumScaleMeters = 1.05,
            .scaleExponent = 1.35,
            .linearAlbedoRgb = chilledSilicateCrustAlbedoRgb,
            .roughness = chilledSilicateCrustRoughness,
            .minimumRoughness = 0.58f,
            .maximumRoughness = 0.90f,
            .temperatureKelvin = volumeSample.temperatureKelvin,
            .normalAlignmentFraction = 0.50,
            .seatingEmbedFraction = 0.14,
        };
    }
    if (!(waterWeight > 0.05)) {
        return {};
    }
    const double waterDepthMeters = sanitizeNonNegativeDouble(worldContext.waterDepthMeters);
    const double shallowClastFactor =
        1.0 - evaluateHermiteSmoothStep(shallowShorelineClastStartDepthMeters, shallowShorelineClastCutoffDepthMeters,
                                        waterDepthMeters);
    if (shallowClastFactor <= 0.05) {
        return {};
    }
    const bool isBiogenicCarbonate = sanitizeClampedUnitDouble(worldContext.biogenicCarbonateFraction) > 0.35;
    const bool selectShallowRoundedCobble =
        !isBiogenicCarbonate && waterDepthMeters < 5.0 && convertBitsToUnitDouble(variantHashBits) > 0.50;
    const glm::vec3 wetLithologyRgb = surfaceExplorer::evaluateLeknerDorfWetRockAlbedoRgb(
        evaluateDataDrivenLithologyAlbedoRgb(worldContext.basaltFraction, worldContext.felsicFraction,
                                             worldContext.carbonateFraction, worldContext.biogenicCarbonateFraction),
        1.0);
    return DetachedClastCandidateProfile{
        .categoryCode = isBiogenicCarbonate ? microClutterCategoryCarbonateRubble
                                            : (selectShallowRoundedCobble ? microClutterCategoryRoundedRiverBoulder
                                                                          : microClutterCategoryShorelineClast),
        .densityWeight = std::clamp(waterWeight * shallowClastFactor, 0.0, 1.0),
        .minimumScaleMeters = selectShallowRoundedCobble ? roundedRiverBoulderMinimumScaleMeters : 0.18,
        .maximumScaleMeters = selectShallowRoundedCobble ? roundedRiverBoulderMaximumScaleMeters : 0.92,
        .scaleExponent = 1.45,
        .linearAlbedoRgb = selectShallowRoundedCobble ? glm::mix(volumeSample.linearAlbedoRgb, wetLithologyRgb, 0.35f)
                                                      : volumeSample.linearAlbedoRgb,
        .roughness = selectShallowRoundedCobble ? 0.32f : volumeSample.roughness,
        .minimumRoughness = selectShallowRoundedCobble ? 0.22f : 0.20f,
        .maximumRoughness = selectShallowRoundedCobble ? 0.48f : 0.85f,
        .temperatureKelvin = volumeSample.temperatureKelvin,
        .normalAlignmentFraction = 0.55,
        .seatingEmbedFraction = 0.16,
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
