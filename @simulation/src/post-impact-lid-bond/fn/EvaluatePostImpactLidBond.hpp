#pragma once

#include "post-impact-lid-bond/schema/LidBondGeometry.hpp"
#include "post-impact-lid-bond/schema/LidBondReading.hpp"

namespace derivean::simulation::postImpact {

[[nodiscard]] LidBondReading evaluatePostImpactLidBond(const LidBondReading& previous,
    LidBondGeometry geometry, double tractionPascals, double ageSeconds);

} // namespace derivean::simulation::postImpact
