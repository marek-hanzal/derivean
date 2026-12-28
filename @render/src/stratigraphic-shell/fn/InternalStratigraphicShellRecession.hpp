#pragma once

#include "breakline-meshlets/constant/BreaklineMeshletConstants.hpp"
#include "breakline-meshlets/schema/CompiledStratigraphicShellBlock.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <utility>

namespace derivean::render::stratigraphicShell::detail {

[[nodiscard]] inline float clampUnit(float value) noexcept {
    return std::clamp(value, 0.0f, 1.0f);
}

[[nodiscard]] inline float hermiteRamp(float lowerEdge, float upperEdge, float value) noexcept {
    const float span = upperEdge - lowerEdge;
    if (!(span > 1.0e-6f)) {
        return value >= upperEdge ? 1.0f : 0.0f;
    }
    const float fraction = clampUnit((value - lowerEdge) / span);
    return fraction * fraction * (3.0f - 2.0f * fraction);
}

[[nodiscard]] inline glm::vec3 safeUnitVector(glm::vec3 vector, glm::vec3 fallbackUnit) noexcept {
    const float lengthMeters = glm::length(vector);
    return (std::isfinite(lengthMeters) && lengthMeters > 1.0e-6f) ? (vector / lengthMeters) : fallbackUnit;
}

[[nodiscard]] inline float evaluateJointRecessionContribution(glm::vec3 positionMeters, glm::vec4 jointAxisAndSpacing,
                                                              float amplitudeMeters, float strengthFraction) noexcept {
    if (amplitudeMeters <= 1.0e-5f || strengthFraction <= 1.0e-5f) {
        return 0.0f;
    }
    const float spacing = std::max(jointAxisAndSpacing.w, 1.0e-3f);
    const float cycles = glm::dot(positionMeters, glm::vec3{jointAxisAndSpacing}) / spacing;
    const float phase = cycles - std::floor(cycles);
    return amplitudeMeters * strengthFraction * std::abs(2.0f * phase - 1.0f);
}

[[nodiscard]] inline glm::vec3 evaluateJointGradientContribution(glm::vec3 positionMeters,
                                                                 glm::vec4 jointAxisAndSpacing, float amplitudeMeters,
                                                                 float strengthFraction) noexcept {
    if (amplitudeMeters <= 1.0e-5f || strengthFraction <= 1.0e-5f) {
        return glm::vec3{0.0f, 0.0f, 0.0f};
    }
    const float spacing = std::max(jointAxisAndSpacing.w, 1.0e-3f);
    const float cycles = glm::dot(positionMeters, glm::vec3{jointAxisAndSpacing}) / spacing;
    const float centeredPhase = 2.0f * (cycles - std::floor(cycles)) - 1.0f;
    if (std::abs(centeredPhase) <= 1.0e-5f) {
        return glm::vec3{0.0f, 0.0f, 0.0f};
    }
    const float slopeMagnitude =
        (2.0f * amplitudeMeters * strengthFraction / spacing) * (centeredPhase >= 0.0f ? 1.0f : -1.0f);
    return glm::vec3{jointAxisAndSpacing} * slopeMagnitude;
}

[[nodiscard]] inline std::pair<float, std::uint32_t> sampleRecessionDepthAndHorizon(
    const engine::breaklineMeshlets::CompiledStratigraphicShellBlock& shellBlock, glm::vec3 positionMeters) noexcept {
    using engine::breaklineMeshlets::maximumStratigraphicShellHorizons;
    using engine::breaklineMeshlets::StratigraphicHorizonRecord;

    const float stratigraphicElevation =
        positionMeters.y +
        shellBlock.referenceOriginAndDipGradients.z * (positionMeters.x - shellBlock.referenceOriginAndDipGradients.x) +
        shellBlock.referenceOriginAndDipGradients.w * (positionMeters.z - shellBlock.referenceOriginAndDipGradients.y);

    const std::uint32_t horizonCount = std::min(shellBlock.horizonCount, maximumStratigraphicShellHorizons);
    std::uint32_t activeIndex = 0U;
    if (horizonCount > 1U && stratigraphicElevation >= shellBlock.horizons[0U].elevationRecessionAndCementation.x) {
        activeIndex = horizonCount - 1U;
        for (std::uint32_t candidate = 0U; candidate < horizonCount; ++candidate) {
            if (stratigraphicElevation <= shellBlock.horizons[candidate].elevationRecessionAndCementation.y) {
                activeIndex = candidate;
                break;
            }
        }
    }

    const StratigraphicHorizonRecord& record = shellBlock.horizons[activeIndex];
    float depthMeters = std::max(0.0f, record.elevationRecessionAndCementation.z);
    const float cleavageAmplitude = std::max(0.0f, shellBlock.cleavageFrame.cleavageModulationParameters.x);
    depthMeters += evaluateJointRecessionContribution(
        positionMeters, shellBlock.cleavageFrame.primaryJointNormalAndSpacingMeters, cleavageAmplitude,
        clampUnit(shellBlock.cleavageFrame.cleavageModulationParameters.z));
    depthMeters += evaluateJointRecessionContribution(
        positionMeters, shellBlock.cleavageFrame.secondaryJointNormalAndSpacingMeters, cleavageAmplitude,
        clampUnit(shellBlock.cleavageFrame.cleavageModulationParameters.w));

    const float notchDepth = std::max(0.0f, shellBlock.cleavageFrame.cleavageModulationParameters.y);
    const float sharpness = clampUnit(record.wetnessDamageAndSharpness.w);
    if (notchDepth > 1.0e-5f && sharpness > 1.0e-5f) {
        const float gapMeters = std::min(std::abs(stratigraphicElevation - record.elevationRecessionAndCementation.x),
                                         std::abs(record.elevationRecessionAndCementation.y - stratigraphicElevation));
        const float widthMeters =
            std::max(0.05f, 0.25f * shellBlock.cleavageFrame.beddingPlaneNormalAndSpacingMeters.w);
        depthMeters += notchDepth * sharpness * (1.0f - hermiteRamp(0.0f, widthMeters, gapMeters));
    }

    return {std::clamp(depthMeters, 0.0f, std::max(0.0f, shellBlock.shellDepthAndTransitionMeters.x)), activeIndex};
}

} // namespace derivean::render::stratigraphicShell::detail
