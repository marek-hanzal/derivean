#include "inclined-shear-release/fn/EvaluateInclinedShearRelease.hpp"

#include "elastoplastic-shear/fn/AdvanceElastoplasticShear.hpp"
#include "elastoplastic-shear/fn/MeasureElastoplasticShear.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

namespace derivean::simulation::inclinedShearRelease {

namespace {

struct ElasticRelease {
    double angularFrequencyRadiansPerSecond;
    double gravityForceNewtons;
    double yieldForceNewtons;
    double yieldDisplacementMeters;
};

struct ReleaseMotion {
    double displacementMeters;
    double speedMetersPerSecond;
};

[[nodiscard]] ReleaseMotion elasticMotion(double equilibriumDisplacementMeters,
    double angularFrequencyRadiansPerSecond, double phaseRadians) noexcept {
    const double halfSine = std::sin(0.5 * phaseRadians);
    return {
        equilibriumDisplacementMeters * (2.0 * halfSine * halfSine),
        equilibriumDisplacementMeters * (angularFrequencyRadiansPerSecond * std::sin(phaseRadians)),
    };
}

[[nodiscard]] std::optional<ReleaseMotion> computeReleaseMotion(
    ElasticRelease release, double massKilograms, double elapsedSeconds) noexcept {
    const double forceRelativeToYield = release.gravityForceNewtons / release.yieldForceNewtons;
    const double phaseRadians = release.angularFrequencyRadiansPerSecond * elapsedSeconds;
    if (!std::isfinite(forceRelativeToYield) || !std::isfinite(phaseRadians)) {
        return std::nullopt;
    }
    const double equilibriumDisplacementMeters = forceRelativeToYield * release.yieldDisplacementMeters;
    if (forceRelativeToYield <= 0.5) {
        // With no yield, the first downhill excursion ends where the elastic solution stops.
        if (phaseRadians > std::numbers::pi && forceRelativeToYield > 0.0) {
            return std::nullopt;
        }
        return elasticMotion(equilibriumDisplacementMeters, release.angularFrequencyRadiansPerSecond, phaseRadians);
    }

    const double yieldPhaseRadians = 2.0 * std::asin(std::sqrt(0.5 / forceRelativeToYield));
    if (phaseRadians <= yieldPhaseRadians) {
        return elasticMotion(equilibriumDisplacementMeters, release.angularFrequencyRadiansPerSecond, phaseRadians);
    }

    // After yield, constant gravity and the constant shear limit leave constant acceleration.
    const double yieldSpeed = elasticMotion(equilibriumDisplacementMeters, release.angularFrequencyRadiansPerSecond,
        yieldPhaseRadians).speedMetersPerSecond;
    const double plasticSeconds = (phaseRadians - yieldPhaseRadians) / release.angularFrequencyRadiansPerSecond;
    const double accelerationMetersPerSecondSquared = (release.gravityForceNewtons - release.yieldForceNewtons) / massKilograms;
    const double speedMetersPerSecond = yieldSpeed + accelerationMetersPerSecondSquared * plasticSeconds;
    // A sub-yield gravitational load can yield transiently and turn once the material stops it.
    constexpr double roundoffTolerance = 32.0 * std::numeric_limits<double>::epsilon();
    if (speedMetersPerSecond < -roundoffTolerance * yieldSpeed) {
        return std::nullopt;
    }
    const double displacementMeters = release.yieldDisplacementMeters +
        (0.5 * yieldSpeed + 0.5 * speedMetersPerSecond) * plasticSeconds;
    return ReleaseMotion{displacementMeters, std::max(0.0, speedMetersPerSecond)};
}

} // namespace

std::optional<InclinedShearResponse> evaluateInclinedShearRelease(
    InclinedShearConfiguration configuration, double elapsedSeconds) noexcept {
    if (!std::isfinite(configuration.massKilograms) || configuration.massKilograms <= 0.0 ||
        !std::isfinite(configuration.gravityMetersPerSecondSquared) || configuration.gravityMetersPerSecondSquared < 0.0 ||
        !std::isfinite(configuration.slopeRadians) || configuration.slopeRadians < 0.0 ||
        configuration.slopeRadians > std::numbers::pi / 2.0 || !std::isfinite(elapsedSeconds) || elapsedSeconds < 0.0) {
        return std::nullopt;
    }
    const auto reference = elastoplasticShear::measureElastoplasticShear(configuration.layer, {});
    if (!reference) {
        return std::nullopt;
    }

    const double slopeSine = std::sin(configuration.slopeRadians);
    const double gravityForce = configuration.massKilograms * (configuration.gravityMetersPerSecondSquared * slopeSine);
    const double yieldForce = configuration.layer.loadedAreaSquareMeters * configuration.layer.shearYieldStressPascals;
    const double frequency = std::sqrt((yieldForce / configuration.massKilograms) / reference->yieldDisplacementMeters);
    const double quarterPeriod = (std::numbers::pi / 2.0) / frequency;
    if (!std::isfinite(gravityForce) || !std::isfinite(quarterPeriod) || quarterPeriod <= 0.0) {
        return std::nullopt;
    }
    const auto motion = computeReleaseMotion(
        {frequency, gravityForce, yieldForce, reference->yieldDisplacementMeters}, configuration.massKilograms, elapsedSeconds);
    if (!motion) {
        return std::nullopt;
    }
    const auto layer = elastoplasticShear::advanceElastoplasticShear(configuration.layer, {}, motion->displacementMeters);
    const double gravityWork = gravityForce * motion->displacementMeters;
    const double kineticEnergy = (0.5 * configuration.massKilograms * motion->speedMetersPerSecond) * motion->speedMetersPerSecond;
    if (!layer || !std::isfinite(gravityWork) || !std::isfinite(kineticEnergy)) {
        return std::nullopt;
    }
    return InclinedShearResponse{
        *layer, elapsedSeconds, quarterPeriod, gravityForce, motion->displacementMeters * slopeSine,
        motion->speedMetersPerSecond, gravityWork, kineticEnergy, 0.0,
    };
}

} // namespace derivean::simulation::inclinedShearRelease
