#pragma once

#include "post-impact-ledge/schema/PostImpactLedgeReading.hpp"

namespace derivean::simulation::postImpact {

[[nodiscard]] std::optional<PostImpactLedgeReading> evaluatePostImpactLedge(bool solid, std::optional<double> releaseAgeSeconds,
    double ageSeconds, double massKilograms, double clearanceMeters, double gravityMetersPerSecondSquared) noexcept;

} // namespace derivean::simulation::postImpact
