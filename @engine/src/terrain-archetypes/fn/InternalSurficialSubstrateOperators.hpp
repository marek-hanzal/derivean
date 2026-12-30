#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/schema/ArchetypeSurfaceMatterSample.hpp"
#include "terrain-archetypes/schema/BiosphereMantleCoverSpecification.hpp"
#include "terrain-archetypes/schema/CryosphereMantleCoverSpecification.hpp"
#include "terrain-archetypes/schema/DebrisMantleCoverSpecification.hpp"
#include "terrain-archetypes/schema/SteepWallWeatheringSpecification.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes::detail {

// Layer 4 (Shared Surficial Operator): data-driven biosphere cover supply from conserved column vegetation carbon.
[[nodiscard]] inline double evaluateBiosphereSupplyFraction(const WorldArchetypeContext& worldContext,
                                                            double minimumCarbonKilogramsPerSquareMeter,
                                                            double fullCarbonKilogramsPerSquareMeter) noexcept {
    const double vegetationCarbonKilogramsPerSquareMeter =
        sanitizeNonNegativeDouble(worldContext.vegetationCarbonKilogramsPerSquareMeter);
    return evaluateHermiteSmoothStep(minimumCarbonKilogramsPerSquareMeter, fullCarbonKilogramsPerSquareMeter,
                                     vegetationCarbonKilogramsPerSquareMeter);
}

// Layer 4 (Shared Surficial Operator): cryosphere snow/frost supply from local lapse temperature and column mass.
[[nodiscard]] inline double evaluateCryosphereClimateSupply(
    const WorldArchetypeContext& worldContext, double localTemperatureKelvin, double thermalColdStartKelvin,
    double thermalColdEndKelvin, double snowMassStartKilogramsPerSquareMeter,
    double snowMassFullKilogramsPerSquareMeter, double surfaceIceStartFraction, double surfaceIceFullFraction,
    bool allowThermalSnowWithoutColumnMass) noexcept {
    const double snowMassSupply =
        evaluateHermiteSmoothStep(snowMassStartKilogramsPerSquareMeter, snowMassFullKilogramsPerSquareMeter,
                                  sanitizeNonNegativeDouble(worldContext.snowMassKilogramsPerSquareMeter));
    const double thermalFreezeGate =
        1.0 - evaluateHermiteSmoothStep(thermalColdStartKelvin, thermalColdEndKelvin, localTemperatureKelvin);
    if (allowThermalSnowWithoutColumnMass) {
        const double authoritativeSnowSupply =
            snowMassSupply * (1.0 - evaluateHermiteSmoothStep(thermalColdStartKelvin + 2.2, thermalColdEndKelvin + 0.8,
                                                              localTemperatureKelvin));
        return std::clamp(std::max(thermalFreezeGate, authoritativeSnowSupply), 0.0, 1.0);
    }
    const double surfaceIceSupply =
        surfaceIceFullFraction > surfaceIceStartFraction
            ? evaluateHermiteSmoothStep(surfaceIceStartFraction, surfaceIceFullFraction,
                                        sanitizeClampedUnitDouble(worldContext.surfaceIceFraction))
            : 0.0;
    return std::clamp(std::max(snowMassSupply, surfaceIceSupply) * thermalFreezeGate, 0.0, 1.0);
}

// Layer 4 (Shared Surficial Operator): gravitational debris mantle (talus scree, moraine till, impact breccia).
inline void applyGravitationalDebrisMantle(ArchetypeSurfaceMatterSample& surfaceInOut,
                                           const DebrisMantleCoverSpecification& specification) noexcept {
    const double coverWeight = std::clamp(specification.coverWeight, 0.0, 1.0);
    if (!(coverWeight > 1.0e-3)) {
        return;
    }
    const float albedoBlendWeight =
        static_cast<float>(std::clamp(specification.albedoBlendScale * coverWeight, 0.0, 1.0));
    const float coverWeightFloat = static_cast<float>(coverWeight);
    surfaceInOut.linearAlbedoRgb =
        glm::mix(surfaceInOut.linearAlbedoRgb, specification.debrisAlbedoLinear, albedoBlendWeight);
    surfaceInOut.roughness = std::lerp(surfaceInOut.roughness, specification.debrisRoughness, coverWeightFloat);
    if (specification.suppressSnowIceCover) {
        surfaceInOut.snowIceCoverFraction = static_cast<float>(1.0 - coverWeight);
    }
    if (specification.allowClassOverride && coverWeight > specification.classOverrideThreshold) {
        surfaceInOut.primaryMatterClass = specification.debrisMatterClass;
        surfaceInOut.secondaryMatterClass = specification.secondaryMatterClass;
        surfaceInOut.secondaryMatterBlend = specification.useExplicitSecondaryBlend
                                                ? specification.explicitSecondaryBlend
                                                : static_cast<float>(std::clamp(1.0 - coverWeight, 0.0, 1.0));
    }
}

// Layer 4 (Shared Surficial Operator): biosphere groundcover (moss, meadow, woodland canopy, scrub, or barren sand).
inline void applyBiosphereGroundcoverMantle(ArchetypeSurfaceMatterSample& surfaceInOut,
                                            const BiosphereMantleCoverSpecification& specification) noexcept {
    const double effectiveWeight =
        specification.useBarrenFallbackBlend
            ? std::clamp(specification.coverWeight, 0.0, 1.0)
            : std::clamp(specification.coverWeight * std::clamp(specification.vegetationSupplyFraction, 0.0, 1.0), 0.0,
                         1.0);
    if (!(effectiveWeight > 1.0e-3)) {
        return;
    }

    const float vegetationFactor = static_cast<float>(std::clamp(specification.vegetationSupplyFraction, 0.0, 1.0));
    const glm::vec3 targetAlbedoLinear =
        specification.useBarrenFallbackBlend
            ? glm::mix(specification.barrenFallbackAlbedoLinear, specification.vegetatedAlbedoLinear, vegetationFactor)
            : specification.vegetatedAlbedoLinear;
    const float targetRoughness =
        specification.useBarrenFallbackBlend
            ? std::lerp(specification.barrenFallbackRoughness, specification.vegetatedRoughness, vegetationFactor)
            : specification.vegetatedRoughness;

    const float albedoBlendWeight =
        static_cast<float>(std::clamp(specification.albedoBlendScale * effectiveWeight, 0.0, 1.0));
    const float weightFloat = static_cast<float>(effectiveWeight);
    surfaceInOut.linearAlbedoRgb = glm::mix(surfaceInOut.linearAlbedoRgb, targetAlbedoLinear, albedoBlendWeight);
    surfaceInOut.roughness = std::lerp(surfaceInOut.roughness, targetRoughness, weightFloat);
    if (specification.wetnessContribution > 0.0f) {
        const float scaledWetness = specification.wetnessContribution * vegetationFactor * weightFloat;
        surfaceInOut.wetnessFraction =
            specification.assignWetnessDirectly ? scaledWetness : std::max(surfaceInOut.wetnessFraction, scaledWetness);
    }

    if (specification.allowClassOverride && effectiveWeight > specification.classOverrideThreshold) {
        const bool isVegetated = !specification.useBarrenFallbackBlend ||
                                 specification.vegetationSupplyFraction > specification.vegetatedClassThreshold;
        surfaceInOut.primaryMatterClass =
            isVegetated ? specification.vegetatedMatterClass : specification.barrenMatterClass;
        surfaceInOut.secondaryMatterClass =
            isVegetated ? specification.vegetatedSecondaryMatterClass : specification.barrenSecondaryMatterClass;
        surfaceInOut.secondaryMatterBlend = specification.useExplicitSecondaryBlend
                                                ? specification.explicitSecondaryBlend
                                                : static_cast<float>(std::clamp(1.0 - effectiveWeight, 0.0, 1.0));
    }
}

// Layer 4 (Shared Surficial Operator): cryosphere snowpack, frost, and compacted blue glacial ice overlay.
inline void applyCryosphereSnowIceMantle(ArchetypeSurfaceMatterSample& surfaceInOut,
                                         const CryosphereMantleCoverSpecification& specification) noexcept {
    const double coverWeight = std::clamp(specification.coverWeight, 0.0, 1.0);
    surfaceInOut.snowIceCoverFraction = std::max(surfaceInOut.snowIceCoverFraction, static_cast<float>(coverWeight));
    if (!(coverWeight > 1.0e-3)) {
        return;
    }

    const float iceWeight = std::clamp(specification.compactedIceWeight, 0.0f, 1.0f);
    const glm::vec3 cryosphereAlbedoLinear =
        glm::mix(specification.snowAlbedoLinear, specification.compactedIceAlbedoLinear, iceWeight);
    const float cryosphereRoughness =
        std::lerp(specification.snowRoughness, specification.compactedIceRoughness, iceWeight);
    const float coverWeightFloat = static_cast<float>(coverWeight);
    surfaceInOut.linearAlbedoRgb = glm::mix(surfaceInOut.linearAlbedoRgb, cryosphereAlbedoLinear, coverWeightFloat);
    surfaceInOut.roughness = std::lerp(surfaceInOut.roughness, cryosphereRoughness, coverWeightFloat);

    if (coverWeight > specification.classOverrideThreshold) {
        if (specification.allowPrimaryIceClass && iceWeight > specification.primaryIceClassThreshold) {
            surfaceInOut.primaryMatterClass = specification.compactedIceMatterClass;
            surfaceInOut.secondaryMatterClass = specification.snowMatterClass;
            surfaceInOut.secondaryMatterBlend = std::clamp(1.0f - iceWeight, 0.0f, 1.0f);
        } else {
            surfaceInOut.primaryMatterClass = specification.snowMatterClass;
            const bool hasSignificantIce = iceWeight > specification.compactedIceSecondaryThreshold;
            surfaceInOut.secondaryMatterClass =
                hasSignificantIce ? specification.compactedIceMatterClass : specification.underlyingBedrockMatterClass;
            surfaceInOut.secondaryMatterBlend =
                hasSignificantIce ? iceWeight : static_cast<float>(std::clamp(1.0 - coverWeight, 0.0, 1.0));
        }
    }
}

// Layer 4 (Shared Surficial Operator): steep-slope bedrock exposure cutting through overlying snow, ice, or regolith.
inline void applySteepSlopeRockExposureOverlay(ArchetypeSurfaceMatterSample& surfaceInOut, double rockExposureWeight,
                                               const glm::vec3& exposedBedrockAlbedoLinear,
                                               float exposedBedrockRoughness, std::uint8_t bedrockMatterClass,
                                               std::uint8_t overlyingMatterClass, double classOverrideThreshold = 0.45,
                                               bool reduceSnowIceCover = true) noexcept {
    const double exposure = std::clamp(rockExposureWeight, 0.0, 1.0);
    if (!(exposure > 1.0e-3)) {
        return;
    }
    const float exposureFloat = static_cast<float>(exposure);
    surfaceInOut.linearAlbedoRgb = glm::mix(surfaceInOut.linearAlbedoRgb, exposedBedrockAlbedoLinear, exposureFloat);
    surfaceInOut.roughness = std::lerp(surfaceInOut.roughness, exposedBedrockRoughness, exposureFloat);
    if (reduceSnowIceCover) {
        surfaceInOut.snowIceCoverFraction = std::min(surfaceInOut.snowIceCoverFraction, 1.0f - exposureFloat);
    }
    if (exposure > classOverrideThreshold) {
        surfaceInOut.primaryMatterClass = bedrockMatterClass;
        surfaceInOut.secondaryMatterClass = overlyingMatterClass;
        surfaceInOut.secondaryMatterBlend = std::clamp(1.0f - exposureFloat, 0.0f, 1.0f);
    }
}

// Layer 4 (Shared Surficial Operator): steep-wall runoff patina and desert manganese varnish overlay.
inline void applySteepWallWeatheringOverlay(ArchetypeSurfaceMatterSample& surfaceInOut,
                                            const SteepWallWeatheringSpecification& specification) noexcept {
    const double steepWallMask =
        1.0 - evaluateHermiteSmoothStep(specification.steepSlopeLowerCosine, specification.steepSlopeUpperCosine,
                                        specification.upwardNormalCosine);
    const double combinedWeight = std::clamp(steepWallMask * std::clamp(specification.verticalZoneGate, 0.0, 1.0) *
                                                 std::clamp(specification.patinaIntensity, 0.0, 1.0),
                                             0.0, 1.0);
    if (specification.useMultiplicativeDarkening) {
        const float darkening = std::min(specification.maximumDarkeningFraction,
                                         specification.primaryStrength * static_cast<float>(combinedWeight) +
                                             specification.extraSteepDarkening * static_cast<float>(steepWallMask));
        surfaceInOut.linearAlbedoRgb *= (1.0f - darkening);
    } else if (combinedWeight > 1.0e-4) {
        const float blendWeight = std::min(specification.maximumDarkeningFraction,
                                           specification.primaryStrength * static_cast<float>(combinedWeight));
        surfaceInOut.linearAlbedoRgb =
            glm::mix(surfaceInOut.linearAlbedoRgb, specification.patinaAlbedoLinear, blendWeight);
    }
}

} // namespace derivean::engine::terrainArchetypes::detail
