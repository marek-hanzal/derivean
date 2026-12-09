#pragma once

#include "post-impact-ledge/schema/PostImpactLedgeReading.hpp"
#include "post-impact-lid-bond/schema/LidBondReading.hpp"

namespace derivean::simulation::postImpact {

[[nodiscard]] std::optional<PostImpactLedgeReading> evaluatePostImpactLedge(const LidBondReading& bond, double ageSeconds,
    double massKilograms, double clearanceMeters, double gravityMetersPerSecondSquared) noexcept;

} // namespace derivean::simulation::postImpact
