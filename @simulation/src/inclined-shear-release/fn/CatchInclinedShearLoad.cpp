#include "inclined-shear-release/fn/CatchInclinedShearLoad.hpp"

#include "elastoplastic-shear/fn/AdvanceElastoplasticShear.hpp"

#include <cmath>
#include <numbers>

namespace derivean::simulation::inclinedShearRelease {

std::optional<InclinedShearResponse> catchInclinedShearLoad(
    InclinedShearConfiguration configuration, InclinedShearResponse released) noexcept {
    if (!(configuration.slopeRadians >= 0.0 && configuration.slopeRadians <= std::numbers::pi / 2.0) ||
        !std::isfinite(released.kineticEnergyJoules) || released.kineticEnergyJoules < 0.0 ||
        !std::isfinite(released.gravityWorkJoules) || released.gravityWorkJoules < 0.0 ||
        !std::isfinite(released.workReturnedToFixtureJoules) || released.workReturnedToFixtureJoules < 0.0) {
        return std::nullopt;
    }
    // The fixture takes the moving load at its present position. Without it, the layer unloads to its plastic offset.
    const auto unloaded = elastoplasticShear::advanceElastoplasticShear(
        configuration.layer, released.layer, released.layer.plasticDisplacementMeters);
    if (!unloaded) {
        return std::nullopt;
    }
    const double returnedElasticWork = released.layer.accumulatedBoundaryWorkJoules - unloaded->accumulatedBoundaryWorkJoules;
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
