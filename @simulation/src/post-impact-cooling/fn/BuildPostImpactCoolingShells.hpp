#pragma once

#include "mixture-cooling/schema/MixtureEnthalpyTable.hpp"
#include "mixture-radial-cooling/schema/MixtureCoolingShell.hpp"
#include "post-impact-pressure-phase/schema/PostImpactPhaseLaw.hpp"

#include <vector>

namespace derivean::simulation::postImpact {

[[nodiscard]] std::vector<mixtureRadialCooling::MixtureCoolingShell> buildPostImpactCoolingShells(
    const mixtureCooling::MixtureEnthalpyTable& enthalpyTable, double firstThicknessMeters, double growth,
    PostImpactPhaseLaw phaseLaw
);

} // namespace derivean::simulation::postImpact
