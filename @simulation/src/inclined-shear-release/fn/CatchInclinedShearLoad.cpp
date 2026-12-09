#include "inclined-shear-release/fn/CatchInclinedShearLoad.hpp"
#include "inclined-shear-release/fn/IsValidInclinedShearConfiguration.hpp"

#include "elastoplastic-shear/fn/AdvanceElastoplasticShear.hpp"

#include <cmath>

namespace derivean::simulation::inclinedShearRelease {

namespace {

[[nodiscard]] bool isNonnegativeFinite(double value) noexcept {
    return std::isfinite(value) && value >= 0.0;
}

} // namespace

std::optional<InclinedShearResponse> catchInclinedShearLoad(
    InclinedShearConfiguration configuration, InclinedShearResponse released) noexcept {
    if (!isValidInclinedShearConfiguration(configuration) ||
        !isNonnegativeFinite(released.elapsedSeconds) ||
        !std::isfinite(released.elasticQuarterPeriodSeconds) || released.elasticQuarterPeriodSeconds <= 0.0 ||
        !isNonnegativeFinite(released.layer.elasticDisplacementMeters) ||
        !isNonnegativeFinite(released.layer.plasticDisplacementMeters) ||
        !isNonnegativeFinite(released.kineticEnergyJoules) ||
        !isNonnegativeFinite(released.gravityWorkJoules) ||
        !isNonnegativeFinite(released.workReturnedToFixtureJoules)) {
        return std::nullopt;
    }
    // The fixture takes the moving load at its present position. Without it, the layer unloads to its plastic offset.
    const auto unloaded = elastoplasticShear::advanceElastoplasticShear(
        configuration.layer, released.layer, released.layer.plasticDisplacementMeters);
    if (!unloaded) {
        return std::nullopt;
    }
    const double returnedElasticWork = released.layer.accumulatedBoundaryWorkJoules - unloaded->accumulatedBoundaryWorkJoules;
    if (!isNonnegativeFinite(returnedElasticWork)) {
        return std::nullopt;
    }
    released.workReturnedToFixtureJoules += released.kineticEnergyJoules + returnedElasticWork;
    released.layer = *unloaded;
    released.gravityForceAlongSlopeNewtons = 0.0;
    released.speedAlongSlopeMetersPerSecond = 0.0;
    released.kineticEnergyJoules = 0.0;
    released.heightDropMeters = unloaded->plasticDisplacementMeters * std::sin(configuration.slopeRadians);
    if (!std::isfinite(released.workReturnedToFixtureJoules) || !std::isfinite(released.heightDropMeters)) {
        return std::nullopt;
    }
    return released;
}

} // namespace derivean::simulation::inclinedShearRelease
