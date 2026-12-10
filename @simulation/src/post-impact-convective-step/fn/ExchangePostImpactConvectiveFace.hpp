#pragma once

#include "mixture-radial-cooling/schema/CompactMixtureCoolingShell.hpp"
#include "mixture-radial-cooling/schema/MixtureCoolingShell.hpp"

#include <array>

namespace derivean::simulation::postImpact {

// Advance the fixed outward convective conductance across one face by backward Euler.
[[nodiscard]] bool exchangePostImpactConvectiveFace(const mixtureCooling::MixtureEnthalpyTable& table,
                                                    const mixtureRadialCooling::MixtureCoolingShell& outerGeometry,
                                                    const mixtureRadialCooling::MixtureCoolingShell& innerGeometry,
                                                    mixtureRadialCooling::CompactMixtureCoolingShell& outer,
                                                    mixtureRadialCooling::CompactMixtureCoolingShell& inner,
                                                    std::array<double, 2> referenceEnthalpies,
                                                    double stepSeconds) noexcept;

} // namespace derivean::simulation::postImpact
