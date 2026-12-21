#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "surface-relief/schema/ImpactCraterOpticalState.hpp"

#include <algorithm>
#include <cmath>
#include <glm/common.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

// Single authoritative impact-crater optical surface albedo response shared by committed planetary craters
// (ApplyAuthoritativeImpactCraterOverlay) and live Day-Time bolide craters (EvaluateLiveBolideCraterLedger) so
// live-to-planetary handoff preserves exact optical polarity and contrast across ejecta rays, walls, and boulders.
inline void applyImpactCraterOpticalOverlay(double excavationDepthMeters, double wallTalusFraction,
                                            double ejectaThicknessMeters, double ejectaRayIntensity,
                                            double brecciaDamageBoost, double boulderCoverage,
                                            double regolithRoughnessVariation,
                                            glm::vec3& matteAlbedoRgbInOut) noexcept {
    const glm::vec3 baseAlbedo = matteAlbedoRgbInOut;
    glm::vec3 updatedAlbedo = baseAlbedo;
    if (regolithRoughnessVariation != 0.0) {
        const float mottlingScale = static_cast<float>(1.0 + 0.14 * std::clamp(regolithRoughnessVariation, -1.0, 1.0));
        updatedAlbedo = glm::clamp(updatedAlbedo * mottlingScale, glm::vec3{0.02f}, glm::vec3{0.55f});
    }
    if (excavationDepthMeters > 0.0 || wallTalusFraction > 0.0) {
        const double excavationShadow = -std::expm1(-std::min(excavationDepthMeters / 8.0, 20.0));
        const float floorDarkening =
            static_cast<float>(std::clamp(0.16 * excavationShadow * (1.0 - 0.55 * wallTalusFraction), 0.0, 0.16));
        const float talusBrightening = static_cast<float>(std::clamp(0.14 * wallTalusFraction, 0.0, 0.14));
        updatedAlbedo =
            glm::clamp(updatedAlbedo * (1.0f - floorDarkening + talusBrightening), glm::vec3{0.02f}, glm::vec3{0.55f});
    }
    if (ejectaThicknessMeters > 0.0 || ejectaRayIntensity > 0.0 || brecciaDamageBoost > 0.0) {
        const double opticalBlanket = -std::expm1(
            -std::min(ejectaThicknessMeters / simulation::crustalImpacts::ejectaOpticalBlanketingScaleMeters, 24.0));
        const float ejectaTint = static_cast<float>(
            std::clamp(0.42 * opticalBlanket + 0.48 * ejectaRayIntensity + 0.16 * brecciaDamageBoost, 0.0, 0.78));
        // Fresh pulverized rock-flour ejecta rays & rim halo are brighter than space-weathered mature regolith.
        const glm::vec3 freshBrecciaAlbedo =
            glm::clamp(baseAlbedo * 2.40f + glm::vec3{0.088f, 0.084f, 0.077f}, glm::vec3{0.0f}, glm::vec3{0.50f});
        updatedAlbedo = glm::mix(updatedAlbedo, freshBrecciaAlbedo, ejectaTint);
    }
    if (boulderCoverage > 0.0) {
        // Freshly cleaved raw bedrock boulders contrast naturally as darker slate-basalt blocks atop bright dusty
        // ejecta.
        const float boulderBlend = static_cast<float>(std::clamp(0.68 * boulderCoverage, 0.0, 0.68));
        const glm::vec3 fracturedBoulderAlbedo =
            glm::clamp(baseAlbedo * 0.68f + glm::vec3{0.015f, 0.015f, 0.016f}, glm::vec3{0.035f}, glm::vec3{0.28f});
        updatedAlbedo = glm::mix(updatedAlbedo, fracturedBoulderAlbedo, boulderBlend);
    }
    matteAlbedoRgbInOut = updatedAlbedo;
}

inline void accumulateImpactCraterOpticalChannels(ImpactCraterOpticalState& stateInOut,
                                                  const glm::vec3& currentMatteAlbedoRgb, double excavationDepthMeters,
                                                  double wallTalusFraction, double ejectaThicknessMeters,
                                                  double ejectaRayIntensity, double brecciaDamageBoost,
                                                  double boulderCoverage, double regolithRoughnessVariation) noexcept {
    if (!stateInOut.active) {
        stateInOut = ImpactCraterOpticalState{
            .baseMatteAlbedoRgb = currentMatteAlbedoRgb,
            .active = true,
        };
    }
    stateInOut.excavationDepthMeters = std::max(stateInOut.excavationDepthMeters, excavationDepthMeters);
    stateInOut.wallTalusFraction = std::max(stateInOut.wallTalusFraction, wallTalusFraction);
    stateInOut.ejectaThicknessMeters += ejectaThicknessMeters;
    stateInOut.ejectaRayIntensity = std::max(stateInOut.ejectaRayIntensity, ejectaRayIntensity);
    stateInOut.brecciaDamageBoost = std::max(stateInOut.brecciaDamageBoost, brecciaDamageBoost);
    stateInOut.boulderCoverage = std::max(stateInOut.boulderCoverage, boulderCoverage);
    stateInOut.regolithRoughnessVariation =
        std::clamp(stateInOut.regolithRoughnessVariation + regolithRoughnessVariation, -1.0, 1.0);
}

inline void applyImpactCraterOpticalState(const ImpactCraterOpticalState& state,
                                          glm::vec3& matteAlbedoRgbOut) noexcept {
    if (!state.active) {
        return;
    }
    matteAlbedoRgbOut = state.baseMatteAlbedoRgb;
    applyImpactCraterOpticalOverlay(state.excavationDepthMeters, state.wallTalusFraction, state.ejectaThicknessMeters,
                                    state.ejectaRayIntensity, state.brecciaDamageBoost, state.boulderCoverage,
                                    state.regolithRoughnessVariation, matteAlbedoRgbOut);
}

// Smoothly composes a live crater overlay on top of an optional prior planetary crater + flow/crust blend:
// the (1 - w) unmodified rock fraction merges associatively with planetary crater channels (zero double-tinting),
// while the w freshly poured flow/crust fraction receives the live crater directly on overlayAlbedoRgb, guaranteeing
// C^2 optical continuity across local-flow boundaries (w -> 0+) and full flow interiors (w == 1).
inline void composeImpactCraterOpticalWithLiveOverlay(ImpactCraterOpticalState& stateInOut,
                                                      glm::vec3& matteAlbedoRgbInOut, double liveExcavationDepthMeters,
                                                      double liveWallTalusFraction, double liveEjectaThicknessMeters,
                                                      double liveEjectaRayIntensity, double liveBrecciaDamageBoost,
                                                      double liveBoulderCoverage) noexcept {
    const float blendWeight = stateInOut.active ? std::clamp(stateInOut.overlayBlendWeight, 0.0f, 1.0f) : 0.0f;
    if (stateInOut.active && blendWeight > 0.0f) {
        glm::vec3 liveOnOverlayAlbedo = stateInOut.overlayAlbedoRgb;
        applyImpactCraterOpticalOverlay(liveExcavationDepthMeters, liveWallTalusFraction, liveEjectaThicknessMeters,
                                        liveEjectaRayIntensity, liveBrecciaDamageBoost, liveBoulderCoverage, 0.0,
                                        liveOnOverlayAlbedo);
        if (blendWeight >= 1.0f) {
            matteAlbedoRgbInOut = liveOnOverlayAlbedo;
            return;
        }
        accumulateImpactCraterOpticalChannels(stateInOut, stateInOut.baseMatteAlbedoRgb, liveExcavationDepthMeters,
                                              liveWallTalusFraction, liveEjectaThicknessMeters, liveEjectaRayIntensity,
                                              liveBrecciaDamageBoost, liveBoulderCoverage, 0.0);
        glm::vec3 mergedRockAlbedo{};
        applyImpactCraterOpticalState(stateInOut, mergedRockAlbedo);
        matteAlbedoRgbInOut = glm::mix(mergedRockAlbedo, liveOnOverlayAlbedo, blendWeight);
        return;
    }

    accumulateImpactCraterOpticalChannels(stateInOut, matteAlbedoRgbInOut, liveExcavationDepthMeters,
                                          liveWallTalusFraction, liveEjectaThicknessMeters, liveEjectaRayIntensity,
                                          liveBrecciaDamageBoost, liveBoulderCoverage, 0.0);
    applyImpactCraterOpticalState(stateInOut, matteAlbedoRgbInOut);
}

} // namespace derivean::engine::surfaceExplorer
