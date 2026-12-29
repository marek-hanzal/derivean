#include "breakline-meshlets/fn/CompileBreaklineMeshlet.hpp"

#include "breakline-meshlets/constant/BreaklineMeshletConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <limits>

namespace derivean::engine::breaklineMeshlets {
namespace {

[[nodiscard]] glm::vec4 normalizeAxisAndClampSpacing(glm::vec4 rawAxisAndSpacing, glm::vec3 fallbackAxis) noexcept {
    const glm::vec3 rawAxis{rawAxisAndSpacing.x, rawAxisAndSpacing.y, rawAxisAndSpacing.z};
    const float axisLength = glm::length(rawAxis);
    const glm::vec3 unitAxis =
        (std::isfinite(axisLength) && axisLength > 1.0e-5f) ? (rawAxis / axisLength) : fallbackAxis;
    const float clampedSpacing =
        (std::isfinite(rawAxisAndSpacing.w) && rawAxisAndSpacing.w > 1.0e-3f) ? rawAxisAndSpacing.w : 1.0f;
    return glm::vec4{unitAxis.x, unitAxis.y, unitAxis.z, clampedSpacing};
}

[[nodiscard]] float wrapUnitPhaseFraction(float rawPhaseOffset) noexcept {
    if (!std::isfinite(rawPhaseOffset)) {
        return 0.0f;
    }
    const float wrapped = rawPhaseOffset - std::floor(rawPhaseOffset);
    return (wrapped >= 0.0f && wrapped < 1.0f) ? wrapped : 0.0f;
}

} // namespace

CompiledStratigraphicShellBlock sanitizeCompiledStratigraphicShellBlock(
    const CompiledStratigraphicShellBlock& rawBlock) noexcept {
    CompiledStratigraphicShellBlock sanitized = rawBlock;
    sanitized.horizonCount = std::min(rawBlock.horizonCount, maximumStratigraphicShellHorizons);
    sanitized.primaryJointAnchorPhaseOffset = wrapUnitPhaseFraction(rawBlock.primaryJointAnchorPhaseOffset);
    sanitized.secondaryJointAnchorPhaseOffset = wrapUnitPhaseFraction(rawBlock.secondaryJointAnchorPhaseOffset);
    sanitized.cleavageFrame.primaryJointNormalAndSpacingMeters = normalizeAxisAndClampSpacing(
        rawBlock.cleavageFrame.primaryJointNormalAndSpacingMeters, glm::vec3{1.0f, 0.0f, 0.0f});
    sanitized.cleavageFrame.secondaryJointNormalAndSpacingMeters = normalizeAxisAndClampSpacing(
        rawBlock.cleavageFrame.secondaryJointNormalAndSpacingMeters, glm::vec3{0.0f, 0.0f, 1.0f});
    sanitized.cleavageFrame.beddingPlaneNormalAndSpacingMeters = normalizeAxisAndClampSpacing(
        rawBlock.cleavageFrame.beddingPlaneNormalAndSpacingMeters, glm::vec3{0.0f, 1.0f, 0.0f});

    if (sanitized.horizonCount > 1U) {
        std::sort(sanitized.horizons.begin(), sanitized.horizons.begin() + sanitized.horizonCount,
                  [](const StratigraphicHorizonRecord& first, const StratigraphicHorizonRecord& second) noexcept {
                      return first.elevationRecessionAndCementation.x < second.elevationRecessionAndCementation.x;
                  });
    }

    float maximumRecessionMeters = std::max(0.0f, sanitized.shellDepthAndTransitionMeters.x);
    float minimumElevationMeters = std::numeric_limits<float>::infinity();
    float maximumElevationMeters = -std::numeric_limits<float>::infinity();
    for (std::uint32_t horizonIndex = 0U; horizonIndex < sanitized.horizonCount; ++horizonIndex) {
        StratigraphicHorizonRecord& horizon = sanitized.horizons[horizonIndex];
        horizon.elevationRecessionAndCementation.z = std::max(0.0f, horizon.elevationRecessionAndCementation.z);
        horizon.elevationRecessionAndCementation.w = std::clamp(horizon.elevationRecessionAndCementation.w, 0.0f, 1.0f);
        horizon.dryReflectanceAndRoughness.w = std::clamp(horizon.dryReflectanceAndRoughness.w, 0.05f, 0.99f);
        horizon.wetnessDamageAndSharpness.x = std::clamp(horizon.wetnessDamageAndSharpness.x, 0.0f, 1.0f);
        horizon.wetnessDamageAndSharpness.y = std::clamp(horizon.wetnessDamageAndSharpness.y, 0.0f, 1.0f);
        horizon.wetnessDamageAndSharpness.z = std::clamp(horizon.wetnessDamageAndSharpness.z, 0.0f, 1.0f);
        horizon.wetnessDamageAndSharpness.w = std::clamp(horizon.wetnessDamageAndSharpness.w, 0.0f, 1.0f);
        maximumRecessionMeters = std::max(maximumRecessionMeters, horizon.elevationRecessionAndCementation.z);
        minimumElevationMeters = std::min(minimumElevationMeters, horizon.elevationRecessionAndCementation.x);
        maximumElevationMeters = std::max(maximumElevationMeters, horizon.elevationRecessionAndCementation.y);
    }

    const float cleavageAmplitudeMeters = std::max(0.0f, sanitized.cleavageFrame.cleavageModulationParameters.x);
    const float beddingPartingNotchDepthMeters = std::max(0.0f, sanitized.cleavageFrame.cleavageModulationParameters.y);
    const float primaryJointStrength = std::clamp(sanitized.cleavageFrame.cleavageModulationParameters.z, 0.0f, 1.0f);
    const float secondaryJointStrength = std::clamp(sanitized.cleavageFrame.cleavageModulationParameters.w, 0.0f, 1.0f);
    const bool shadingOnlyCleavage =
        (sanitized.blockFlags & stratigraphicShellBlockFlagShadingOnlyCleavageNormals) != 0U;
    const float cleavageGeometricDepthMeters =
        shadingOnlyCleavage ? 0.0f : cleavageAmplitudeMeters * (primaryJointStrength + secondaryJointStrength);
    sanitized.shellDepthAndTransitionMeters.x =
        maximumRecessionMeters + cleavageGeometricDepthMeters + beddingPartingNotchDepthMeters;
    if (sanitized.horizonCount > 0U && std::isfinite(minimumElevationMeters) && std::isfinite(maximumElevationMeters)) {
        sanitized.farTransitionAndElevationBoundsMeters.y = minimumElevationMeters;
        sanitized.farTransitionAndElevationBoundsMeters.z = maximumElevationMeters;
    }
    return sanitized;
}

} // namespace derivean::engine::breaklineMeshlets
