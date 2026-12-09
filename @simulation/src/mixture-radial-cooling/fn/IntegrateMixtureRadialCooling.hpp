#pragma once

#include "mixture-cooling/schema/MixtureEnthalpyTable.hpp"
#include "mixture-radial-cooling/schema/MixtureCoolingBoundary.hpp"
#include "mixture-radial-cooling/schema/MixtureCoolingShell.hpp"

#include <functional>
#include <optional>
#include <span>

namespace derivean::simulation::mixtureRadialCooling {

using PrepareCoolingStep = void (*)(std::span<MixtureCoolingShell> shells, double surfaceTemperatureKelvin) noexcept;

using ObserveCoolingStep = std::function<void(std::span<const MixtureCoolingShell> shells,
    double surfaceTemperatureKelvin, double ageSeconds)>;

// Evolves shell enthalpy from age zero. Space receives the time integral of the boundary flux.
[[nodiscard]] std::optional<MixtureCoolingBoundary> integrateMixtureRadialCooling(
    const mixtureCooling::MixtureEnthalpyTable& enthalpyTable, std::span<MixtureCoolingShell> shells,
    double initialSurfaceTemperatureKelvin, double surfaceResistance, double emissivity,
    double firstStepSeconds, double stepGrowth, double elapsedSeconds,
    PrepareCoolingStep prepareStep = nullptr, const ObserveCoolingStep& observeStep = {}
);

} // namespace derivean::simulation::mixtureRadialCooling
