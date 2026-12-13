#pragma once

#include "hydrostatics/schema/HydrostaticProfile.hpp"
#include "shell-support/schema/SupportSection.hpp"

#include <vector>

namespace derivean::simulation::planet {

[[nodiscard]] bool integrateSupport(const HydrostaticProfile& profile, std::size_t layer, double outerMeters,
                                    double energyJoulesPerKilogram, double durationSeconds,
                                    std::vector<SupportSection>& sections, double& connectedFraction,
                                    double& thicknessMeters);

} // namespace derivean::simulation::planet
