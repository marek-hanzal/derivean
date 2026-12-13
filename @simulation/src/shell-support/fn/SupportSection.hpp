#pragma once

#include "hydrostatics/schema/HydrostaticProfile.hpp"
#include "shell-support/schema/SupportQuadrature.hpp"

namespace derivean::simulation::planet {

[[nodiscard]] bool integrateSupport(const HydrostaticProfile& profile, double outerMeters, double innerMeters,
                                    double energyJoulesPerKilogram, double durationSeconds,
                                    SupportQuadrature& quadrature, double& connectedFraction, double& thicknessMeters);

} // namespace derivean::simulation::planet
