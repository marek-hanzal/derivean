#pragma once

#include "mixture-cooling/schema/MixtureEnthalpyTable.hpp"
#include "mixture-radial-cooling/schema/MixtureCoolingBoundary.hpp"
#include "mixture-radial-cooling/schema/MixtureCoolingShell.hpp"

#include <optional>
#include <span>

namespace derivean::simulation::mixtureRadialCooling {

// Evolves shell enthalpy from age zero. Space receives the time integral of the boundary flux.
[[nodiscard]] std::optional<MixtureCoolingBoundary> integrateMixtureRadialCooling(
    const mixtureCooling::MixtureEnthalpyTable& enthalpyTable, std::span<MixtureCoolingShell> shells,
    double initialSurfaceTemperatureKelvin, double surfaceResistance, double emissivity,
    double firstStepSeconds, double stepGrowth, double elapsedSeconds
);

} // namespace derivean::simulation::mixtureRadialCooling
