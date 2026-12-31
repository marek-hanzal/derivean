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

} // namespace

double resolveSandboxSolarElapsedSeconds(const simulation::time::SampleTime& sampleTime, std::uint64_t astronomySeed,
                                         const glm::dvec3& unitDirection, SandboxLightingPreset preset) noexcept {
    constexpr double solarDaySeconds = 86'400.0;
    constexpr int sampleCount = 72;
    const glm::dvec3 normal = glm::normalize(unitDirection);
    const glm::dvec3 localEast = computeLocalEastTangent(normal);

    double bestElapsedSeconds = 0.0;
    double bestScore = -std::numeric_limits<double>::infinity();

    for (int sampleIndex = 0; sampleIndex < sampleCount; ++sampleIndex) {
        const double candidateSeconds =
            (static_cast<double>(sampleIndex) / static_cast<double>(sampleCount)) * solarDaySeconds;
        const auto astronomy =
            engine::surfaceSession::evaluatePlanetSkyAstronomy(sampleTime, true, candidateSeconds, astronomySeed);
        const glm::dvec3 sunDirection{astronomy.planet.sunDirectionUnit.coordinateX,
                                      astronomy.planet.sunDirectionUnit.coordinateY,
                                      astronomy.planet.sunDirectionUnit.coordinateZ};
        const double sineElevation = glm::dot(normal, sunDirection);
        const double eastComponent = glm::dot(localEast, sunDirection);

        double score = 0.0;
        switch (preset) {
        case SandboxLightingPreset::Noon:
            score = sineElevation;
            break;
        case SandboxLightingPreset::Morning: {
            constexpr double targetSine = 0.56;
            const double hemispherePenalty = eastComponent >= 0.0 ? 0.0 : 0.75;
            score = -std::abs(sineElevation - targetSine) - hemispherePenalty;
            break;
        }
        case SandboxLightingPreset::GoldenHour: {
            constexpr double targetSine = 0.24;
            const double hemispherePenalty = eastComponent <= 0.0 ? 0.0 : 0.75;
            score = -std::abs(sineElevation - targetSine) - hemispherePenalty;
            break;
        }
        case SandboxLightingPreset::Twilight: {
            constexpr double targetSine = 0.05;
            const double hemispherePenalty = eastComponent <= 0.0 ? 0.0 : 0.35;
            score = -std::abs(sineElevation - targetSine) - hemispherePenalty;
            break;
        }
        case SandboxLightingPreset::Custom:
            score = sineElevation;
            break;
        }
        if (score > bestScore) {
            bestScore = score;
            bestElapsedSeconds = candidateSeconds;
        }
    }
    return bestElapsedSeconds;
}

double computeSandboxSolarElevationDegrees(const simulation::time::SampleTime& sampleTime, std::uint64_t astronomySeed,
                                           const glm::dvec3& unitDirection, double localElapsedSeconds) noexcept {
    const auto astronomy =
        engine::surfaceSession::evaluatePlanetSkyAstronomy(sampleTime, true, localElapsedSeconds, astronomySeed);
    const glm::dvec3 sunDirection{astronomy.planet.sunDirectionUnit.coordinateX,
                                  astronomy.planet.sunDirectionUnit.coordinateY,
                                  astronomy.planet.sunDirectionUnit.coordinateZ};
    const double sineElevation = std::clamp(glm::dot(glm::normalize(unitDirection), sunDirection), -1.0, 1.0);
    return std::asin(sineElevation) * (180.0 / std::numbers::pi);
}

} // namespace derivean::sandbox
