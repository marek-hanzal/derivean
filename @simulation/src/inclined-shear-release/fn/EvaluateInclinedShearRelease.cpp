#include "inclined-shear-release/fn/EvaluateInclinedShearRelease.hpp"
#include "inclined-shear-release/fn/IsValidInclinedShearConfiguration.hpp"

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

[[nodiscard]] ReleaseMotion elasticMotion(ElasticRelease release, double forceRelativeToYield, double phaseRadians) noexcept {
    const double halfSine = std::sin(0.5 * phaseRadians);
    // Scale each oscillation term before applying the yield displacement. The elastic
    // equilibrium displacement can overflow even while the motion up to yield is finite.
    const double displacementRelativeToYield = (forceRelativeToYield * halfSine) * (2.0 * halfSine);
    const double scaledPhaseSine = forceRelativeToYield * std::sin(phaseRadians);
    return {
        release.yieldDisplacementMeters * displacementRelativeToYield,
        release.angularFrequencyRadiansPerSecond * (release.yieldDisplacementMeters * scaledPhaseSine),
    };
}

[[nodiscard]] std::optional<ReleaseMotion> computeReleaseMotion(
    ElasticRelease release, double massKilograms, double elapsedSeconds) noexcept {
    const double forceRelativeToYield = release.gravityForceNewtons / release.yieldForceNewtons;
    const double phaseRadians = release.angularFrequencyRadiansPerSecond * elapsedSeconds;
    if (!std::isfinite(forceRelativeToYield) || !std::isfinite(phaseRadians)) {
        return std::nullopt;
    }
    if (forceRelativeToYield <= 0.5) {
        // With no yield, the first downhill excursion ends where the elastic solution stops.
        if (phaseRadians > std::numbers::pi && forceRelativeToYield > 0.0) {
            return std::nullopt;
        }
        return elasticMotion(release, forceRelativeToYield, phaseRadians);
    }

    const double yieldPhaseRadians = 2.0 * std::asin(std::sqrt(0.5 / forceRelativeToYield));
    if (phaseRadians <= yieldPhaseRadians) {
        return elasticMotion(release, forceRelativeToYield, phaseRadians);
    }

    // After yield, constant gravity and the constant shear limit leave constant acceleration.
    const double yieldSpeed = elasticMotion(release, forceRelativeToYield, yieldPhaseRadians).speedMetersPerSecond;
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
    if (!isValidInclinedShearConfiguration(configuration) || !std::isfinite(elapsedSeconds) || elapsedSeconds < 0.0) {
        return std::nullopt;
    }
    const auto reference = elastoplasticShear::measureElastoplasticShear(configuration.layer, {});
    if (!reference) {
        return std::nullopt;
    }

    const double slopeSine = std::sin(configuration.slopeRadians);
    const double gravityForce = configuration.massKilograms * (configuration.gravityMetersPerSecondSquared * slopeSine);
    const double yieldForce = configuration.layer.loadedAreaSquareMeters * configuration.layer.shearYieldStressPascals;
    // Square roots keep intermediates in range for sqrt(yield force / (mass * yield displacement)).
    const double frequency = std::sqrt(yieldForce) /
        (std::sqrt(configuration.massKilograms) * std::sqrt(reference->yieldDisplacementMeters));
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
