#pragma once

#include "settling-enthalpy/schema/CoupledSettlingConfiguration.hpp"
#include "settling-enthalpy/schema/CoupledShellReading.hpp"
#include "settling-enthalpy/schema/SettlingInventory.hpp"
#include "settling-enthalpy/schema/SettlingThermalShell.hpp"

#include <span>

namespace derivean::simulation::settlingEnthalpy {

[[nodiscard]] CoupledShellReading readSettlingShell(
    const CoupledSettlingConfiguration& configuration, const SettlingThermalShell& shell,
    double volumeCubicMeters, double innerRadiusMeters, double outerRadiusMeters
) noexcept;

[[nodiscard]] SettlingInventory measureSettlingRegion(
    const CoupledSettlingConfiguration& configuration, std::span<const SettlingThermalShell> shells,
    std::span<const double> radiiMeters, double volumeCubicMeters, double fixedInteriorMassKilograms
) noexcept;

} // namespace derivean::simulation::settlingEnthalpy
