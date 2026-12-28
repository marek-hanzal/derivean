#include "stratigraphic-shell/fn/EvaluateStratigraphicShellRaymarch.hpp"

#include "breakline-meshlets/constant/BreaklineMeshletConstants.hpp"
#include "stratigraphic-shell/constant/StratigraphicShellConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>

namespace derivean::render::stratigraphicShell {
namespace {

using engine::breaklineMeshlets::CompiledStratigraphicShellBlock;
using engine::breaklineMeshlets::maximumStratigraphicShellHorizons;
using engine::breaklineMeshlets::StratigraphicHorizonRecord;

[[nodiscard]] float clampUnitInterval(float value) noexcept {
    return std::clamp(value, 0.0f, 1.0f);
}

[[nodiscard]] float evaluateHermiteStep(float lowerEdge, float upperEdge, float value) noexcept {
    const float span = upperEdge - lowerEdge;
    if (!(span > 1.0e-6f)) {
        return value >= upperEdge ? 1.0f : 0.0f;
    }
    const float normalized = clampUnitInterval((value - lowerEdge) / span);
    return normalized * normalized * (3.0f - 2.0f * normalized);
}

[[nodiscard]] glm::vec3 safeNormalizeVector(glm::vec3 vector, glm::vec3 fallbackUnit) noexcept {
    const float vectorLength = glm::length(vector);
    return (std::isfinite(vectorLength) && vectorLength > 1.0e-6f) ? (vector / vectorLength) : fallbackUnit;
}

[[nodiscard]] std::pair<float, std::uint32_t> sampleBlockRecessionAndHorizon(
    const CompiledStratigraphicShellBlock& shellBlock, glm::vec3 chartPositionMeters) noexcept {
    const float stratigraphicElevationMeters =
        chartPositionMeters.y +
        shellBlock.referenceOriginAndDipGradients.z *
            (chartPositionMeters.x - shellBlock.referenceOriginAndDipGradients.x) +
        shellBlock.referenceOriginAndDipGradients.w *
            (chartPositionMeters.z - shellBlock.referenceOriginAndDipGradients.y);

    const std::uint32_t horizonCount = std::min(shellBlock.horizonCount, maximumStratigraphicShellHorizons);
    std::uint32_t horizonIndex = 0U;
    if (horizonCount > 1U &&
        stratigraphicElevationMeters >= shellBlock.horizons[0U].elevationRecessionAndCementation.x) {
        horizonIndex = horizonCount - 1U;
        for (std::uint32_t candidateIndex = 0U; candidateIndex < horizonCount; ++candidateIndex) {
            if (stratigraphicElevationMeters <=
                shellBlock.horizons[candidateIndex].elevationRecessionAndCementation.y) {
                horizonIndex = candidateIndex;
                break;
            }
        }
    }

    const StratigraphicHorizonRecord& activeHorizon = shellBlock.horizons[horizonIndex];
    float recessionMeters = std::max(0.0f, activeHorizon.elevationRecessionAndCementation.z);

    const float cleavageAmplitude = std::max(0.0f, shellBlock.cleavageFrame.cleavageModulationParameters.x);
    const float primaryWeight = clampUnitInterval(shellBlock.cleavageFrame.cleavageModulationParameters.z);
    if (cleavageAmplitude > 1.0e-5f && primaryWeight > 1.0e-5f) {
        const glm::vec3 primaryAxis{shellBlock.cleavageFrame.primaryJointNormalAndSpacingMeters};
        const float spacingMeters = std::max(shellBlock.cleavageFrame.primaryJointNormalAndSpacingMeters.w, 1.0e-3f);
        const float projectedCycles = glm::dot(chartPositionMeters, primaryAxis) / spacingMeters;
        const float fractionalCycle = projectedCycles - std::floor(projectedCycles);
        recessionMeters += cleavageAmplitude * primaryWeight * std::abs(2.0f * fractionalCycle - 1.0f);
    }

    const float notchDepth = std::max(0.0f, shellBlock.cleavageFrame.cleavageModulationParameters.y);
    const float partingSharpness = clampUnitInterval(activeHorizon.wetnessDamageAndSharpness.w);
    if (notchDepth > 1.0e-5f && partingSharpness > 1.0e-5f) {
        const float nearestGap =
            std::min(std::abs(stratigraphicElevationMeters - activeHorizon.elevationRecessionAndCementation.x),
                     std::abs(activeHorizon.elevationRecessionAndCementation.y - stratigraphicElevationMeters));
        const float partingWidth =
            std::max(0.05f, 0.25f * shellBlock.cleavageFrame.beddingPlaneNormalAndSpacingMeters.w);
        recessionMeters += notchDepth * partingSharpness * (1.0f - evaluateHermiteStep(0.0f, partingWidth, nearestGap));
    }

    const float maximumDepth = std::max(0.0f, shellBlock.shellDepthAndTransitionMeters.x);
    return {std::clamp(recessionMeters, 0.0f, maximumDepth), horizonIndex};
}

[[nodiscard]] float traceOverhangSelfShadow(const CompiledStratigraphicShellBlock& shellBlock,
                                            glm::vec3 hitPositionMeters, float hitRayDepthMeters,
                                            glm::vec3 wallNormalUnit, glm::vec3 hitNormalUnit,
                                            glm::vec3 lightDirectionUnit, float fadeWeight,
                                            std::uint32_t requestedShadowSteps) noexcept {
    if (glm::dot(hitNormalUnit, lightDirectionUnit) <= 0.0f) {
        return 0.0f;
    }
    const float outwardCosine = glm::dot(lightDirectionUnit, wallNormalUnit);
    if (outwardCosine <= 1.0e-4f || hitRayDepthMeters <= 1.0e-3f) {
        return 1.0f;
    }
    const std::uint32_t stepCount =
        std::clamp(requestedShadowSteps, minimumShellRaymarchSteps, maximumShellRaymarchSteps);
    const float exitDistanceMeters = hitRayDepthMeters / outwardCosine;
    const float shellDepthFloor = std::max(shellBlock.shellDepthAndTransitionMeters.x * fadeWeight, 1.0e-3f);
    float peakOcclusion = 0.0f;

    for (std::uint32_t stepIndex = 1U; stepIndex <= stepCount; ++stepIndex) {
        const float fraction = static_cast<float>(stepIndex) / static_cast<float>(stepCount);
        const glm::vec3 probePointMeters = hitPositionMeters + lightDirectionUnit * (exitDistanceMeters * fraction);
        const float rayDepthMeters = hitRayDepthMeters * (1.0f - fraction);
        const auto [blockerRecessionMeters, blockerHorizon] =
            sampleBlockRecessionAndHorizon(shellBlock, probePointMeters);
        (void)blockerHorizon;
        const float penetrationMeters = rayDepthMeters - blockerRecessionMeters * fadeWeight;
        if (penetrationMeters > 0.0f) {
            peakOcclusion = std::max(peakOcclusion, clampUnitInterval(penetrationMeters / (0.25f * shellDepthFloor)));
        }
    }
    return 1.0f + fadeWeight * ((1.0f - peakOcclusion) - 1.0f);
}

} // namespace

float evaluateStratigraphicShellDistanceFadeWeight(const CompiledStratigraphicShellBlock& shellBlock,
                                                   float distanceFromObserverMeters) noexcept {
    const float nearRamp = evaluateHermiteStep(shellBlock.shellDepthAndTransitionMeters.y,
                                               shellBlock.shellDepthAndTransitionMeters.z, distanceFromObserverMeters);
    const float farRamp =
        1.0f - evaluateHermiteStep(shellBlock.shellDepthAndTransitionMeters.w,
                                   shellBlock.farTransitionAndElevationBoundsMeters.x, distanceFromObserverMeters);
    return clampUnitInterval(nearRamp * farRamp);
}

StratigraphicShellRaymarchResult evaluateStratigraphicShellRaymarchReference(
    const CompiledStratigraphicShellBlock& shellBlock, const StratigraphicShellRaymarchInput& queryInput) noexcept {
    const glm::vec3 wallNormalUnit = safeNormalizeVector(queryInput.macroWallUnitNormal, glm::vec3{1.0f, 0.0f, 0.0f});
    const glm::vec3 viewUnit = safeNormalizeVector(queryInput.viewRayDirectionUnit, -wallNormalUnit);
    const glm::vec3 lightUnit = safeNormalizeVector(queryInput.lightDirectionUnit, glm::vec3{0.0f, 1.0f, 0.0f});
    const float fadeWeight =
        evaluateStratigraphicShellDistanceFadeWeight(shellBlock, queryInput.distanceFromObserverMeters);

    StratigraphicShellRaymarchResult result{
        .hitPositionMeters = queryInput.entryPositionMeters,
        .displacedRayDepthMeters = 0.0f,
        .surfaceUnitNormal = wallNormalUnit,
        .overhangSelfShadowVisibility = 1.0f,
        .effectiveAlbedoRedGreenBlue = glm::vec3{0.4f, 0.4f, 0.4f},
        .effectiveRoughness = 0.85f,
        .cementationFraction = 0.5f,
        .shellFadeWeight = fadeWeight,
        .hitHorizonIndex = 0U,
        .hitValid = false,
    };

    const std::uint32_t horizonCount = std::min(shellBlock.horizonCount, maximumStratigraphicShellHorizons);
    if (horizonCount == 0U) {
        return result;
    }

    const auto [rawEntryRecession, entryHorizon] =
        sampleBlockRecessionAndHorizon(shellBlock, queryInput.entryPositionMeters);
    result.hitHorizonIndex = entryHorizon;
    result.hitValid = true;

    const float effectiveShellDepthMeters = std::max(0.0f, shellBlock.shellDepthAndTransitionMeters.x) * fadeWeight;
    float hitRayDepthMeters = 0.0f;

    if (effectiveShellDepthMeters > 1.0e-4f && rawEntryRecession * fadeWeight > 1.0e-4f) {
        const std::uint32_t linearSteps =
            std::clamp(queryInput.linearStepCount, minimumShellRaymarchSteps, maximumShellRaymarchSteps);
        const std::uint32_t binarySteps =
            std::clamp(queryInput.binaryRefinementStepCount, minimumShellRaymarchSteps, maximumShellRaymarchSteps);
        const float inwardCosine = std::max(-glm::dot(viewUnit, wallNormalUnit), minimumInwardViewCosine);
        const float maximumTravelMeters = effectiveShellDepthMeters / inwardCosine;

        float lowerTravelMeters = 0.0f;
        float upperTravelMeters = maximumTravelMeters;
        std::uint32_t lowerHorizon = entryHorizon;
        std::uint32_t upperHorizon = entryHorizon;

        for (std::uint32_t stepIndex = 1U; stepIndex <= linearSteps; ++stepIndex) {
            const float candidateTravel =
                maximumTravelMeters * (static_cast<float>(stepIndex) / static_cast<float>(linearSteps));
            const auto [sampleRecession, sampleHorizon] =
                sampleBlockRecessionAndHorizon(shellBlock, queryInput.entryPositionMeters + viewUnit * candidateTravel);
            if (candidateTravel * inwardCosine >= sampleRecession * fadeWeight) {
                upperTravelMeters = candidateTravel;
                upperHorizon = sampleHorizon;
                break;
            }
            lowerTravelMeters = candidateTravel;
            lowerHorizon = sampleHorizon;
        }

        for (std::uint32_t refinementIndex = 0U; refinementIndex < binarySteps; ++refinementIndex) {
            const float midpointTravel = 0.5f * (lowerTravelMeters + upperTravelMeters);
            const auto [midpointRecession, midpointHorizon] =
                sampleBlockRecessionAndHorizon(shellBlock, queryInput.entryPositionMeters + viewUnit * midpointTravel);
            if (midpointTravel * inwardCosine >= midpointRecession * fadeWeight) {
                upperTravelMeters = midpointTravel;
                upperHorizon = midpointHorizon;
            } else {
                lowerTravelMeters = midpointTravel;
                lowerHorizon = midpointHorizon;
            }
        }

        result.hitPositionMeters = queryInput.entryPositionMeters + viewUnit * upperTravelMeters;
        result.displacedRayDepthMeters = upperTravelMeters;
        hitRayDepthMeters = upperTravelMeters * inwardCosine;
        result.hitHorizonIndex = upperHorizon;

        glm::vec3 analyticalNormal = wallNormalUnit;
        if (lowerHorizon != upperHorizon) {
            const glm::vec3 beddingUpUnit =
                safeNormalizeVector(glm::vec3{shellBlock.referenceOriginAndDipGradients.z, 1.0f,
                                              shellBlock.referenceOriginAndDipGradients.w},
                                    glm::vec3{0.0f, 1.0f, 0.0f});
            analyticalNormal = glm::dot(viewUnit, beddingUpUnit) < 0.0f ? beddingUpUnit : -beddingUpUnit;
        } else {
            const float cleavageAmplitude = std::max(0.0f, shellBlock.cleavageFrame.cleavageModulationParameters.x);
            const float primaryWeight = clampUnitInterval(shellBlock.cleavageFrame.cleavageModulationParameters.z);
            if (cleavageAmplitude > 1.0e-5f && primaryWeight > 1.0e-5f) {
                glm::vec3 jointAxis = safeNormalizeVector(
                    glm::vec3{shellBlock.cleavageFrame.primaryJointNormalAndSpacingMeters}, wallNormalUnit);
                if (glm::dot(jointAxis, wallNormalUnit) < 0.0f) {
                    jointAxis = -jointAxis;
                }
                analyticalNormal = safeNormalizeVector(
                    wallNormalUnit + (0.5f * primaryWeight) * (jointAxis - wallNormalUnit), wallNormalUnit);
            }
        }
        result.surfaceUnitNormal =
            safeNormalizeVector(wallNormalUnit + fadeWeight * (analyticalNormal - wallNormalUnit), wallNormalUnit);
    }

    const StratigraphicHorizonRecord& hitHorizon = shellBlock.horizons[result.hitHorizonIndex];
    const float poreSaturation = clampUnitInterval(hitHorizon.wetnessDamageAndSharpness.y);
    const float moistureScale = 1.0f - clampUnitInterval(hitHorizon.wetnessDamageAndSharpness.x) * poreSaturation;
    result.effectiveAlbedoRedGreenBlue = glm::vec3{hitHorizon.dryReflectanceAndRoughness} * moistureScale;
    result.effectiveRoughness =
        std::clamp(hitHorizon.dryReflectanceAndRoughness.w * (1.0f - 0.35f * poreSaturation), 0.05f, 0.99f);
    result.cementationFraction = clampUnitInterval(hitHorizon.elevationRecessionAndCementation.w);
    result.overhangSelfShadowVisibility =
        traceOverhangSelfShadow(shellBlock, result.hitPositionMeters, hitRayDepthMeters, wallNormalUnit,
                                result.surfaceUnitNormal, lightUnit, fadeWeight, queryInput.shadowStepCount);
    return result;
}

} // namespace derivean::render::stratigraphicShell
