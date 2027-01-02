#include "scene/fn/ResolveSandboxScenePose.hpp"

#include "surface-session/fn/EvaluatePlanetSkyObservation.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <limits>
#include <numbers>

namespace derivean::sandbox {
namespace {

[[nodiscard]] glm::dvec3 computeLocalEastTangent(const glm::dvec3& unitDirection) noexcept {
    const glm::dvec3 polarAxis{0.0, 1.0, 0.0};
    const glm::dvec3 eastCandidate = glm::cross(polarAxis, unitDirection);
    const double length = glm::length(eastCandidate);
    if (length > 1.0e-6) {
        return eastCandidate / length;
    }
    return {1.0, 0.0, 0.0};
}

[[nodiscard]] double scoreSolarCandidate(double sineElevation, double eastComponent, SandboxLightingPreset preset,
                                         std::optional<double> explicitTargetSolarElevationDegrees,
                                         bool preferWesternHemisphereSun) noexcept {
    if (explicitTargetSolarElevationDegrees.has_value()) {
        const double targetSine =
            std::sin(std::clamp(*explicitTargetSolarElevationDegrees, -89.0, 89.0) * (std::numbers::pi / 180.0));
        const double hemispherePenalty =
            preferWesternHemisphereSun ? (eastComponent <= 0.0 ? 0.0 : 0.65) : (eastComponent >= 0.0 ? 0.0 : 0.65);
        return -std::abs(sineElevation - targetSine) - hemispherePenalty;
    }

    switch (preset) {
    case SandboxLightingPreset::Noon:
        return sineElevation;
    case SandboxLightingPreset::Night:
        return -sineElevation;
    case SandboxLightingPreset::Morning: {
        constexpr double targetSine = 0.56;
        const double hemispherePenalty = eastComponent >= 0.0 ? 0.0 : 0.75;
        return -std::abs(sineElevation - targetSine) - hemispherePenalty;
    }
    case SandboxLightingPreset::GoldenHour: {
        constexpr double targetSine = 0.24;
        const double hemispherePenalty = eastComponent <= 0.0 ? 0.0 : 0.75;
        return -std::abs(sineElevation - targetSine) - hemispherePenalty;
    }
    case SandboxLightingPreset::Twilight: {
        constexpr double targetSine = 0.05;
        const double hemispherePenalty = eastComponent <= 0.0 ? 0.0 : 0.35;
        return -std::abs(sineElevation - targetSine) - hemispherePenalty;
    }
    case SandboxLightingPreset::Custom:
        return sineElevation;
    }
    return sineElevation;
}

} // namespace

double resolveSandboxSolarElapsedSeconds(const simulation::time::SampleTime& sampleTime, std::uint64_t astronomySeed,
                                         const glm::dvec3& unitDirection, SandboxLightingPreset preset,
                                         double seasonalDayOffset,
                                         std::optional<double> explicitTargetSolarElevationDegrees,
                                         bool preferWesternHemisphereSun) noexcept {
    constexpr double solarDaySeconds = 86'400.0;
    constexpr int coarseSampleCount = 96;
    const double baseOffsetSeconds = std::max(0.0, seasonalDayOffset) * solarDaySeconds;
    const glm::dvec3 normal = glm::normalize(unitDirection);
    const glm::dvec3 localEast = computeLocalEastTangent(normal);

    const auto evaluateScoreAt = [&](double candidateSeconds) noexcept {
        const glm::dvec3 sunDirection = computeSandboxSunDirectionUnit(sampleTime, astronomySeed, candidateSeconds);
        return scoreSolarCandidate(glm::dot(normal, sunDirection), glm::dot(localEast, sunDirection), preset,
                                   explicitTargetSolarElevationDegrees, preferWesternHemisphereSun);
    };

    double bestElapsedSeconds = baseOffsetSeconds;
    double bestScore = -std::numeric_limits<double>::infinity();
    for (int sampleIndex = 0; sampleIndex < coarseSampleCount; ++sampleIndex) {
        const double candidateSeconds =
            baseOffsetSeconds +
            (static_cast<double>(sampleIndex) / static_cast<double>(coarseSampleCount)) * solarDaySeconds;
        const double score = evaluateScoreAt(candidateSeconds);
        if (score > bestScore) {
            bestScore = score;
            bestElapsedSeconds = candidateSeconds;
        }
    }

    // Refine around the winning solar bracket so twilight (-0.6 deg) and eclipse elevations lock within < 0.05 deg.
    double stepSeconds = solarDaySeconds / static_cast<double>(coarseSampleCount);
    for (int refinementPass = 0; refinementPass < 8; ++refinementPass) {
        stepSeconds *= 0.5;
        for (const double offsetSign : {-1.0, 1.0}) {
            const double candidateSeconds = std::max(0.0, bestElapsedSeconds + offsetSign * stepSeconds);
            const double score = evaluateScoreAt(candidateSeconds);
            if (score > bestScore) {
                bestScore = score;
                bestElapsedSeconds = candidateSeconds;
            }
        }
    }
    return bestElapsedSeconds;
}

glm::dvec3 computeSandboxSunDirectionUnit(const simulation::time::SampleTime& sampleTime, std::uint64_t astronomySeed,
                                          double localElapsedSeconds) noexcept {
    const auto astronomy =
        engine::surfaceSession::evaluatePlanetSkyAstronomy(sampleTime, true, localElapsedSeconds, astronomySeed);
    return glm::normalize(glm::dvec3{astronomy.planet.sunDirectionUnit.coordinateX,
                                     astronomy.planet.sunDirectionUnit.coordinateY,
                                     astronomy.planet.sunDirectionUnit.coordinateZ});
}

double computeSandboxSolarElevationDegrees(const simulation::time::SampleTime& sampleTime, std::uint64_t astronomySeed,
                                           const glm::dvec3& unitDirection, double localElapsedSeconds) noexcept {
    const glm::dvec3 sunDirection = computeSandboxSunDirectionUnit(sampleTime, astronomySeed, localElapsedSeconds);
    const double sineElevation = std::clamp(glm::dot(glm::normalize(unitDirection), sunDirection), -1.0, 1.0);
    return std::asin(sineElevation) * (180.0 / std::numbers::pi);
}

void computeSandboxOrientationTowardWorldDirection(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                   const glm::dvec3& targetWorldDirectionUnit,
                                                   double pitchOffsetRadians, double& yawRadiansOut,
                                                   double& pitchRadiansOut) noexcept {
    const glm::dvec3 normalizedTarget = glm::normalize(targetWorldDirectionUnit);
    const double eastComponent = glm::dot(normalizedTarget, explorer.east);
    const double upComponent = std::clamp(glm::dot(normalizedTarget, explorer.up), -1.0, 1.0);
    const double southComponent = glm::dot(normalizedTarget, explorer.south);
    constexpr double pitchLimitRadians = 89.0 * std::numbers::pi / 180.0;
    yawRadiansOut = std::atan2(eastComponent, -southComponent);
    pitchRadiansOut = std::clamp(std::asin(upComponent) + pitchOffsetRadians, -pitchLimitRadians, pitchLimitRadians);
}

} // namespace derivean::sandbox
