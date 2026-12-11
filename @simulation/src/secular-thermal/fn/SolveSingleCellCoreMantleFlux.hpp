#pragma once

#include "secular-thermal/schema/MantleLayerThermalParameters.hpp"

namespace derivean::simulation::secularThermal {

// Solves the implicit single-cell core-mantle boundary flux q_CMB [W/m^2 surface-projected]
// consistent with the lower-mantle enthalpy update H_lower(t + dt) = H_lower0 + q_CMB * dt
// for a trial core temperature T_CMB, and outputs dq_CMB / dT_CMB for global Newton closure.
[[nodiscard]] double solveSingleCellImplicitCoreFluxWattsPerSquareMeter(
    double candidateCoreTemperatureKelvin, double equilibriumMantleEnthalpyJoulesPerSquareMeter,
    double preCoreMantleEnthalpyJoulesPerSquareMeter, double preCoreMantleTemperatureKelvin,
    double conductiveSurfaceConductance, double convectiveSurfacePrefactor, double adiabaticBaseTemperatureRatio,
    const MantleLayerThermalParameters& lowerLayer, double stepDeltaSeconds, double& cubeRootSeedInOut,
    double& sensitivityToCoreTemperatureOut) noexcept;

} // namespace derivean::simulation::secularThermal
