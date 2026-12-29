#include "stratigraphic-shell/fn/EvaluateStratigraphicShellRaymarch.hpp"

#include "breakline-meshlets/constant/BreaklineMeshletConstants.hpp"
#include "stratigraphic-shell/constant/StratigraphicShellConstants.hpp"
#include "stratigraphic-shell/fn/InternalStratigraphicShellRecession.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>

namespace derivean::render::stratigraphicShell {
namespace {

using detail::clampUnit;
using detail::computeShellLocalPositionMeters;
using detail::evaluateJointGradientContribution;
using detail::evaluateSingleJointSetPhaseFraction;
using detail::evaluateStratigraphicElevationMeters;
using detail::hermiteRamp;
using detail::safeUnitVector;
using detail::sampleRecessionDepthAndHorizon;
using engine::breaklineMeshlets::CompiledStratigraphicShellBlock;
using engine::breaklineMeshlets::maximumStratigraphicShellHorizons;
using engine::breaklineMeshlets::StratigraphicHorizonRecord;
using engine::breaklineMeshlets::stratigraphicShellBlockFlagShadingOnlyCleavageNormals;

[[nodiscard]] glm::vec3 evaluateCleavageAndPartingShadingNormal(const CompiledStratigraphicShellBlock& shellBlock,
                                                                glm::vec3 hitPositionMeters, glm::vec3 wallNormal,
                                                                std::uint32_t hitHorizonIndex,
                                                                float fadeWeight) noexcept {
    const glm::vec3 localPositionMeters = computeShellLocalPositionMeters(shellBlock, hitPositionMeters);
    const float cleavageAmplitude = std::max(0.0f, shellBlock.cleavageFrame.cleavageModulationParameters.x);
    glm::vec3 surfaceGradient =
        (evaluateJointGradientContribution(localPositionMeters,
                                           shellBlock.cleavageFrame.primaryJointNormalAndSpacingMeters,
                                           shellBlock.primaryJointAnchorPhaseOffset, cleavageAmplitude,
                                           clampUnit(shellBlock.cleavageFrame.cleavageModulationParameters.z)) +
         evaluateJointGradientContribution(localPositionMeters,
                                           shellBlock.cleavageFrame.secondaryJointNormalAndSpacingMeters,
                                           shellBlock.secondaryJointAnchorPhaseOffset, cleavageAmplitude,
                                           clampUnit(shellBlock.cleavageFrame.cleavageModulationParameters.w))) *
        fadeWeight;
    if ((shellBlock.blockFlags & stratigraphicShellBlockFlagShadingOnlyCleavageNormals) != 0U && fadeWeight > 1.0e-5f) {
        const StratigraphicHorizonRecord& hitHorizon = shellBlock.horizons[hitHorizonIndex];
        const float partingSharpness = clampUnit(hitHorizon.wetnessDamageAndSharpness.w);
        if (partingSharpness > 1.0e-5f) {
            const float stratigraphicElevationMeters =
                evaluateStratigraphicElevationMeters(shellBlock, hitPositionMeters);
            const float bottomGapMeters =
                std::abs(stratigraphicElevationMeters - hitHorizon.elevationRecessionAndCementation.x);
            const float topGapMeters =
                std::abs(hitHorizon.elevationRecessionAndCementation.y - stratigraphicElevationMeters);
            const float partingWidthMeters =
                std::max(0.05f, 0.25f * shellBlock.cleavageFrame.beddingPlaneNormalAndSpacingMeters.w);
            const float notchFactor =
                1.0f - hermiteRamp(0.0f, partingWidthMeters, std::min(bottomGapMeters, topGapMeters));
            if (notchFactor > 1.0e-5f) {
                const glm::vec3 beddingUp = safeUnitVector(glm::vec3{shellBlock.referenceOriginAndDipGradients.z, 1.0f,
                                                                     shellBlock.referenceOriginAndDipGradients.w},
                                                           glm::vec3{0.0f, 1.0f, 0.0f});
                const float partingSign = bottomGapMeters <= topGapMeters ? 1.0f : -1.0f;
                surfaceGradient += beddingUp * (partingSign * 0.35f * partingSharpness * notchFactor * fadeWeight);
            }
        }
    }
    const glm::vec3 tangentGradient = surfaceGradient - wallNormal * glm::dot(surfaceGradient, wallNormal);
    return safeUnitVector(wallNormal + tangentGradient, wallNormal);
}

[[nodiscard]] float traceLocalOverhangShadow(const CompiledStratigraphicShellBlock& shellBlock,
                                             glm::vec3 hitPositionMeters, float hitDepthMeters, glm::vec3 wallNormal,
                                             glm::vec3 hitNormal, glm::vec3 lightUnit, float fadeWeight,
                                             std::uint32_t requestedSteps) noexcept {
    if (glm::dot(hitNormal, lightUnit) <= 0.0f) {
        return 0.0f;
    }
    const float outwardCosine = glm::dot(lightUnit, wallNormal);
    if (outwardCosine <= 1.0e-4f || hitDepthMeters <= 1.0e-3f) {
        return 1.0f;
    }
    const std::uint32_t stepCount = std::clamp(requestedSteps, minimumShellRaymarchSteps, maximumShellRaymarchSteps);
    const float exitDistance = hitDepthMeters / outwardCosine;
    const float shellDepthFloor = std::max(shellBlock.shellDepthAndTransitionMeters.x * fadeWeight, 1.0e-3f);
    float peakOcclusion = 0.0f;
    for (std::uint32_t stepIndex = 1U; stepIndex <= stepCount; ++stepIndex) {
        const float fraction = static_cast<float>(stepIndex) / static_cast<float>(stepCount);
        const glm::vec3 probeMeters = hitPositionMeters + lightUnit * (exitDistance * fraction);
        const auto [blockerRecession, blockerHorizon] = sampleRecessionDepthAndHorizon(shellBlock, probeMeters);
        (void)blockerHorizon;
        const float penetration = hitDepthMeters * (1.0f - fraction) - blockerRecession * fadeWeight;
        if (penetration > 0.0f) {
            peakOcclusion = std::max(peakOcclusion, clampUnit(penetration / (0.25f * shellDepthFloor)));
        }
    }
    return 1.0f - fadeWeight * peakOcclusion;
}

} // namespace

float evaluateStratigraphicShellDistanceFadeWeight(const CompiledStratigraphicShellBlock& shellBlock,
                                                   float distanceFromObserverMeters) noexcept {
    const float nearWeight = hermiteRamp(shellBlock.shellDepthAndTransitionMeters.y,
                                         shellBlock.shellDepthAndTransitionMeters.z, distanceFromObserverMeters);
    const float farWeight =
        1.0f - hermiteRamp(shellBlock.shellDepthAndTransitionMeters.w,
                           shellBlock.farTransitionAndElevationBoundsMeters.x, distanceFromObserverMeters);
    return clampUnit(nearWeight * farWeight);
}

float evaluateStratigraphicShellElevationMeters(const CompiledStratigraphicShellBlock& shellBlock,
                                                glm::vec3 chartPositionMeters) noexcept {
    return evaluateStratigraphicElevationMeters(shellBlock, chartPositionMeters);
}

glm::vec2 evaluateStratigraphicShellJointPhases(const CompiledStratigraphicShellBlock& shellBlock,
                                                glm::vec3 chartPositionMeters) noexcept {
    const glm::vec3 localPositionMeters = computeShellLocalPositionMeters(shellBlock, chartPositionMeters);
    return glm::vec2{evaluateSingleJointSetPhaseFraction(localPositionMeters,
                                                         shellBlock.cleavageFrame.primaryJointNormalAndSpacingMeters,
                                                         shellBlock.primaryJointAnchorPhaseOffset),
                     evaluateSingleJointSetPhaseFraction(localPositionMeters,
                                                         shellBlock.cleavageFrame.secondaryJointNormalAndSpacingMeters,
                                                         shellBlock.secondaryJointAnchorPhaseOffset)};
}

StratigraphicShellRaymarchResult evaluateStratigraphicShellRaymarchReference(
    const CompiledStratigraphicShellBlock& shellBlock, const StratigraphicShellRaymarchInput& queryInput) noexcept {
    const glm::vec3 wallNormal = safeUnitVector(queryInput.macroWallUnitNormal, glm::vec3{1.0f, 0.0f, 0.0f});
    const glm::vec3 viewUnit = safeUnitVector(queryInput.viewRayDirectionUnit, -wallNormal);
    const glm::vec3 lightUnit = safeUnitVector(queryInput.lightDirectionUnit, glm::vec3{0.0f, 1.0f, 0.0f});
    const float fadeWeight =
        evaluateStratigraphicShellDistanceFadeWeight(shellBlock, queryInput.distanceFromObserverMeters);

    StratigraphicShellRaymarchResult result{
        .hitPositionAndDisplacedDepthMeters = glm::vec4{queryInput.entryPositionMeters, 0.0f},
        .surfaceNormalAndShadowVisibility = glm::vec4{wallNormal, 1.0f},
        .effectiveAlbedoAndRoughness = glm::vec4{0.4f, 0.4f, 0.4f, 0.85f},
        .cementationFraction = 0.5f,
        .shellFadeWeight = fadeWeight,
        .hitHorizonIndex = 0U,
        .hitValid = 0U,
    };

    if (std::min(shellBlock.horizonCount, maximumStratigraphicShellHorizons) == 0U) {
        return result;
    }

    const auto [rawEntryRecession, entryHorizon] =
        sampleRecessionDepthAndHorizon(shellBlock, queryInput.entryPositionMeters);
    result.hitHorizonIndex = entryHorizon;

    const float trueInwardCosine = -glm::dot(viewUnit, wallNormal);
    const float effectiveDepthMeters = std::max(0.0f, shellBlock.shellDepthAndTransitionMeters.x) * fadeWeight;
    glm::vec3 hitPositionMeters = queryInput.entryPositionMeters;
    glm::vec3 resolvedNormal = wallNormal;
    float hitRayDepthMeters = 0.0f;

    if (trueInwardCosine <= 1.0e-4f) {
        result.hitValid = 0U;
    } else if (effectiveDepthMeters <= 1.0e-4f || rawEntryRecession * fadeWeight <= 1.0e-4f) {
        result.hitValid = 1U;
        resolvedNormal = evaluateCleavageAndPartingShadingNormal(shellBlock, hitPositionMeters, wallNormal,
                                                                 entryHorizon, fadeWeight);
    } else {
        const std::uint32_t linearSteps =
            std::clamp(queryInput.linearStepCount, minimumShellRaymarchSteps, maximumShellRaymarchSteps);
        const std::uint32_t binarySteps =
            std::clamp(queryInput.binaryRefinementStepCount, minimumShellRaymarchSteps, maximumShellRaymarchSteps);
        const float maximumTravelMeters = effectiveDepthMeters / std::max(trueInwardCosine, minimumInwardViewCosine);

        float lowerTravel = 0.0f;
        float upperTravel = maximumTravelMeters;
        std::uint32_t lowerHorizon = entryHorizon;
        std::uint32_t upperHorizon = entryHorizon;
        bool foundBracket = false;

        for (std::uint32_t stepIndex = 1U; stepIndex <= linearSteps; ++stepIndex) {
            const float candidateTravel =
                maximumTravelMeters * (static_cast<float>(stepIndex) / static_cast<float>(linearSteps));
            const auto [sampleRecession, sampleHorizon] =
                sampleRecessionDepthAndHorizon(shellBlock, queryInput.entryPositionMeters + viewUnit * candidateTravel);
            if (candidateTravel * trueInwardCosine >= sampleRecession * fadeWeight) {
                upperTravel = candidateTravel;
                upperHorizon = sampleHorizon;
                foundBracket = true;
                break;
            }
            lowerTravel = candidateTravel;
            lowerHorizon = sampleHorizon;
        }

        if (foundBracket) {
            for (std::uint32_t refinement = 0U; refinement < binarySteps; ++refinement) {
                const float midpointTravel = 0.5f * (lowerTravel + upperTravel);
                const auto [midpointRecession, midpointHorizon] = sampleRecessionDepthAndHorizon(
                    shellBlock, queryInput.entryPositionMeters + viewUnit * midpointTravel);
                if (midpointTravel * trueInwardCosine >= midpointRecession * fadeWeight) {
                    upperTravel = midpointTravel;
                    upperHorizon = midpointHorizon;
                } else {
                    lowerTravel = midpointTravel;
                    lowerHorizon = midpointHorizon;
                }
            }

            hitPositionMeters = queryInput.entryPositionMeters + viewUnit * upperTravel;
            hitRayDepthMeters = upperTravel * trueInwardCosine;
            result.hitPositionAndDisplacedDepthMeters = glm::vec4{hitPositionMeters, upperTravel};
            result.hitHorizonIndex = upperHorizon;
            result.hitValid = 1U;

            if (lowerHorizon != upperHorizon) {
                const glm::vec3 beddingUp = safeUnitVector(glm::vec3{shellBlock.referenceOriginAndDipGradients.z, 1.0f,
                                                                     shellBlock.referenceOriginAndDipGradients.w},
                                                           glm::vec3{0.0f, 1.0f, 0.0f});
                const glm::vec3 beddingNormal = glm::dot(viewUnit, beddingUp) < 0.0f ? beddingUp : -beddingUp;
                resolvedNormal = safeUnitVector(wallNormal + fadeWeight * (beddingNormal - wallNormal), wallNormal);
            } else {
                resolvedNormal = evaluateCleavageAndPartingShadingNormal(shellBlock, hitPositionMeters, wallNormal,
                                                                         upperHorizon, fadeWeight);
            }
        }
    }

    const StratigraphicHorizonRecord& hitHorizon = shellBlock.horizons[result.hitHorizonIndex];
    const float poreSaturation = clampUnit(hitHorizon.wetnessDamageAndSharpness.y);
    const float moistureScale = 1.0f - clampUnit(hitHorizon.wetnessDamageAndSharpness.x) * poreSaturation;
    const float shadowVisibility =
        traceLocalOverhangShadow(shellBlock, hitPositionMeters, hitRayDepthMeters, wallNormal, resolvedNormal,
                                 lightUnit, fadeWeight, queryInput.shadowStepCount);

    result.surfaceNormalAndShadowVisibility = glm::vec4{resolvedNormal, shadowVisibility};
    result.effectiveAlbedoAndRoughness =
        glm::vec4{glm::vec3{hitHorizon.dryReflectanceAndRoughness} * moistureScale,
                  std::clamp(hitHorizon.dryReflectanceAndRoughness.w * (1.0f - 0.35f * poreSaturation), 0.05f, 0.99f)};
    result.cementationFraction = clampUnit(hitHorizon.elevationRecessionAndCementation.w);
    return result;
}

} // namespace derivean::render::stratigraphicShell
