#pragma once

#include "mixture-cooling/schema/MixtureEnthalpyTable.hpp"
#include "mixture-radial-cooling/schema/MixtureCoolingShell.hpp"

#include <vector>

namespace derivean::simulation::postImpact {

[[nodiscard]] std::vector<mixtureRadialCooling::MixtureCoolingShell> buildPostImpactCoolingShells(
    const mixtureCooling::MixtureEnthalpyTable& enthalpyTable, double firstThicknessMeters, double growth
);

} // namespace derivean::simulation::postImpact
