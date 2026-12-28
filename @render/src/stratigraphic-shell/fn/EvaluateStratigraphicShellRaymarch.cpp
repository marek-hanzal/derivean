#include "stratigraphic-shell/fn/EvaluateStratigraphicShellRaymarch.hpp"

#include "breakline-meshlets/constant/BreaklineMeshletConstants.hpp"
#include "stratigraphic-shell/constant/StratigraphicShellConstants.hpp"
#include "stratigraphic-shell/fn/InternalStratigraphicShellRecession.hpp"

#include <algorithm>
#include <cstdint>
#include <glm/geometric.hpp>

namespace derivean::render::stratigraphicShell {
namespace {

using detail::clampUnit;
using detail::evaluateJointGradientContribution;
using detail::hermiteRamp;
using detail::safeUnitVector;
using detail::sampleRecessionDepthAndHorizon;
using engine::breaklineMeshlets::CompiledStratigraphicShellBlock;
using engine::breaklineMeshlets::maximumStratigraphicShellHorizons;
using engine::breaklineMeshlets::StratigraphicHorizonRecord;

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
                const float cleavageAmplitude = std::max(0.0f, shellBlock.cleavageFrame.cleavageModulationParameters.x);
                const glm::vec3 cleavageGradient =
                    (evaluateJointGradientContribution(
                         hitPositionMeters, shellBlock.cleavageFrame.primaryJointNormalAndSpacingMeters,
                         cleavageAmplitude, clampUnit(shellBlock.cleavageFrame.cleavageModulationParameters.z)) +
                     evaluateJointGradientContribution(
                         hitPositionMeters, shellBlock.cleavageFrame.secondaryJointNormalAndSpacingMeters,
                         cleavageAmplitude, clampUnit(shellBlock.cleavageFrame.cleavageModulationParameters.w))) *
                    fadeWeight;
                const glm::vec3 tangentGradient =
                    cleavageGradient - wallNormal * glm::dot(cleavageGradient, wallNormal);
                resolvedNormal = safeUnitVector(wallNormal + tangentGradient, wallNormal);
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
