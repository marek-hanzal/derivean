#include "post-impact-ledge/fn/EvaluatePostImpactLedge.hpp"

#include "vertical-drop/fn/EvaluateVerticalDrop.hpp"

#include <cmath>

namespace derivean::simulation::postImpact {

std::optional<PostImpactLedgeReading> evaluatePostImpactLedge(const LidBondReading& bond, double ageSeconds,
    double massKilograms, double clearanceMeters, double gravityMetersPerSecondSquared) noexcept {
    if (!std::isfinite(ageSeconds) || ageSeconds < 0.0) return std::nullopt;
    if (!bond.contact) return PostImpactLedgeReading{};
    if (!bond.fractureAgeSeconds || ageSeconds < *bond.fractureAgeSeconds) return PostImpactLedgeReading{true, std::nullopt};
    // Sample the fall from the recorded fracture instant, regardless of how the clock reached this age.
    const auto fall = verticalDrop::evaluateVerticalDrop(massKilograms, clearanceMeters, gravityMetersPerSecondSquared,
        ageSeconds - *bond.fractureAgeSeconds);
    if (!fall) return std::nullopt;
    return PostImpactLedgeReading{true, fall};
}

} // namespace derivean::simulation::postImpact
