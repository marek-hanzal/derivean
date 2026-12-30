#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/schema/ArchetypeSurfaceMatterSample.hpp"
#include "terrain-archetypes/schema/StratifiedSoilCutBankSpecification.hpp"
#include "terrain-archetypes/schema/SurficialWetZoneSpecification.hpp"

#include <algorithm>
#include <cmath>
#include <glm/common.hpp>
#include <glm/vec3.hpp>
#include <numbers>

namespace derivean::engine::terrainArchetypes::detail {

// Layer 4 (Shared Surficial Operator): wet channels, damp cobble/gravel bars, mirror pools, and aerated cascade foam.
inline void applySurficialWetZoneOverlay(ArchetypeSurfaceMatterSample& surfaceInOut,
                                         const SurficialWetZoneSpecification& specification) noexcept {
    const double coverWeight = std::clamp(specification.coverWeight, 0.0, 1.0);
    if (!(coverWeight > 1.0e-3)) {
        return;
    }
    const float weightFloat = static_cast<float>(coverWeight);
    surfaceInOut.linearAlbedoRgb =
        glm::mix(surfaceInOut.linearAlbedoRgb, specification.surfaceAlbedoLinear, weightFloat);
    surfaceInOut.roughness = std::lerp(surfaceInOut.roughness, specification.targetRoughness, weightFloat);
    if (specification.useMaximumWetness) {
        surfaceInOut.wetnessFraction =
            std::max(surfaceInOut.wetnessFraction, specification.targetWetnessFraction * weightFloat);
    } else {
        surfaceInOut.wetnessFraction =
            std::lerp(surfaceInOut.wetnessFraction, specification.targetWetnessFraction, weightFloat);
    }
    if (specification.overrideMatterClasses && coverWeight > specification.classOverrideThreshold) {
        surfaceInOut.primaryMatterClass = specification.primaryMatterClass;
        surfaceInOut.secondaryMatterClass = specification.secondaryMatterClass;
        surfaceInOut.secondaryMatterBlend = std::clamp(specification.secondaryMatterBlend, 0.0f, 1.0f);
    }
}

// Layer 4 (Shared Surficial Operator): stratified soil cut-bank horizon exposure (O -> A -> B -> C + seepage +
// outcrop).
inline void applyStratifiedSoilCutBankOverlay(ArchetypeSurfaceMatterSample& surfaceInOut,
                                              const StratifiedSoilCutBankSpecification& specification) noexcept {
    const double cutBankWeight = std::clamp(specification.cutBankWeight, 0.0, 1.0);
    if (!(cutBankWeight > 1.0e-3)) {
        return;
    }

    const double depthBelowRimMeters = std::max(0.0, specification.depthBelowRimMeters);
    const double mossCurtainTongue =
        (1.0 - evaluateHermiteSmoothStep(0.65, 2.55, depthBelowRimMeters - 0.75 * specification.rillWave)) *
        evaluateHermiteSmoothStep(0.28, 0.72,
                                  0.55 * specification.mesoPatchNoise + 0.45 * specification.finePatchNoise);
    const glm::vec3 horizonOrganicRgb =
        glm::mix(specification.organicHorizonAlbedoLinear, specification.mossCurtainAlbedoLinear,
                 static_cast<float>(std::clamp(0.45 * (1.0 - evaluateHermiteSmoothStep(0.0, 1.1, depthBelowRimMeters)) +
                                                   0.65 * mossCurtainTongue,
                                               0.0, 0.88)));
    const double strataBand = 0.5 + 0.5 * std::sin(2.0 * std::numbers::pi * (depthBelowRimMeters / 2.6));
    const glm::vec3 horizonSubsoilRgb = glm::mix(
        specification.subsoilDarkAlbedoLinear, specification.subsoilOchreAlbedoLinear,
        static_cast<float>(std::clamp(0.32 + 0.42 * strataBand + 0.26 * specification.microTuftNoise, 0.0, 1.0)));

    const double blendOrganicToTopsoil = evaluateHermiteSmoothStep(1.25, 2.25, depthBelowRimMeters);
    const double blendTopsoilToSubsoil = evaluateHermiteSmoothStep(3.4, 4.7, depthBelowRimMeters);
    glm::vec3 cutBankAlbedoRgb = glm::mix(glm::mix(horizonOrganicRgb, specification.topsoilHorizonAlbedoLinear,
                                                   static_cast<float>(blendOrganicToTopsoil)),
                                          horizonSubsoilRgb, static_cast<float>(blendTopsoilToSubsoil));

    const double seepageDarkening =
        1.0 - 0.26 * (1.0 - evaluateHermiteSmoothStep(0.3, 2.4, std::max(0.0, specification.heightAboveChannelMeters)));
    cutBankAlbedoRgb *= static_cast<float>(seepageDarkening * (0.84 + 0.22 * (0.5 + 0.5 * specification.rillWave)));

    const double bedrockOutcropMask =
        evaluateHermiteSmoothStep(6.0, 8.6, depthBelowRimMeters) *
        evaluateHermiteSmoothStep(0.40, 0.78, specification.outerBendMask) *
        evaluateHermiteSmoothStep(0.45, 0.76,
                                  0.55 * specification.mesoPatchNoise + 0.45 * specification.finePatchNoise);
    cutBankAlbedoRgb =
        glm::mix(cutBankAlbedoRgb, specification.parentBedrockAlbedoLinear, static_cast<float>(bedrockOutcropMask));
    const float cutBankRoughness = std::lerp(std::lerp(0.92f, 0.84f, static_cast<float>(blendTopsoilToSubsoil)), 0.74f,
                                             static_cast<float>(bedrockOutcropMask));

    const float cutBankFloat = static_cast<float>(cutBankWeight);
    surfaceInOut.linearAlbedoRgb = glm::mix(surfaceInOut.linearAlbedoRgb, cutBankAlbedoRgb, cutBankFloat);
    surfaceInOut.roughness = std::lerp(surfaceInOut.roughness, cutBankRoughness, cutBankFloat);
    if (cutBankWeight > 0.45) {
        surfaceInOut.primaryMatterClass =
            bedrockOutcropMask > 0.50 ? specification.parentBedrockMatterClass : specification.soilMatterClass;
        surfaceInOut.secondaryMatterClass = specification.mossMatterClass;
        surfaceInOut.secondaryMatterBlend =
            static_cast<float>(std::clamp(1.0 - 0.72 * blendOrganicToTopsoil, 0.0, 1.0));
    }
}

// Layer 4 / 5 finalization: sanitizes albedo, clamps roughness/wetness/snow/blends, and records lapse temperature.
inline void finalizeArchetypeSurfaceMatterSample(ArchetypeSurfaceMatterSample& surfaceInOut,
                                                 double localTemperatureKelvin, float minimumRoughness,
                                                 float maximumRoughness, float maximumWetness = 1.0f) noexcept {
    surfaceInOut.linearAlbedoRgb = sanitizeLinearAlbedoRgb(surfaceInOut.linearAlbedoRgb);
    surfaceInOut.roughness = std::clamp(surfaceInOut.roughness, minimumRoughness, maximumRoughness);
    surfaceInOut.temperatureKelvin = static_cast<float>(std::max(localTemperatureKelvin, 50.0));
    surfaceInOut.wetnessFraction = std::clamp(surfaceInOut.wetnessFraction, 0.0f, maximumWetness);
    surfaceInOut.snowIceCoverFraction = std::clamp(surfaceInOut.snowIceCoverFraction, 0.0f, 1.0f);
    surfaceInOut.stratigraphicBandPhase = std::clamp(surfaceInOut.stratigraphicBandPhase, 0.0f, 1.0f);
    surfaceInOut.secondaryMatterBlend = std::clamp(surfaceInOut.secondaryMatterBlend, 0.0f, 1.0f);
}

} // namespace derivean::engine::terrainArchetypes::detail
