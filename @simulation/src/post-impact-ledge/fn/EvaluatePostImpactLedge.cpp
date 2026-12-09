#include "post-impact-ledge/fn/EvaluatePostImpactLedge.hpp"

#include "vertical-drop/fn/EvaluateVerticalDrop.hpp"

#include <cmath>

namespace derivean::simulation::postImpact {

std::optional<PostImpactLedgeReading> evaluatePostImpactLedge(bool solid, std::optional<double> releaseAgeSeconds,
    double ageSeconds, double massKilograms, double clearanceMeters, double gravityMetersPerSecondSquared) noexcept {
    if (!std::isfinite(ageSeconds) || ageSeconds < 0.0) return std::nullopt;
    if (!solid) return PostImpactLedgeReading{};
    if (!releaseAgeSeconds || ageSeconds < *releaseAgeSeconds) return PostImpactLedgeReading{true, std::nullopt};
    // Sample the fall from the recorded fracture instant, regardless of how the clock reached this age.
    const auto fall = verticalDrop::evaluateVerticalDrop(massKilograms, clearanceMeters, gravityMetersPerSecondSquared,
        ageSeconds - *releaseAgeSeconds);
    if (!fall) return std::nullopt;
    return PostImpactLedgeReading{true, fall};
}

} // namespace derivean::simulation::postImpact
