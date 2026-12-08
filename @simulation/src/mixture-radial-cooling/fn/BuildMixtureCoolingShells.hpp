#pragma once

#include "mixture-cooling/schema/MixtureEnthalpyTable.hpp"
#include "mixture-radial-cooling/schema/MixtureCoolingShell.hpp"
#include "settling-enthalpy/schema/CoupledSettlingConfiguration.hpp"
#include "settling-enthalpy/schema/CoupledShellReading.hpp"

#include <span>
#include <vector>

namespace derivean::simulation::mixtureRadialCooling {

[[nodiscard]] std::vector<MixtureCoolingShell> buildMixtureCoolingShells(
    const settlingEnthalpy::CoupledSettlingConfiguration& configuration,
    const mixtureCooling::MixtureEnthalpyTable& enthalpyTable,
    std::span<const settlingEnthalpy::CoupledShellReading> source,
    double conductivityWattsPerMeterKelvin, double firstThicknessMeters, double growth
);

} // namespace derivean::simulation::mixtureRadialCooling
