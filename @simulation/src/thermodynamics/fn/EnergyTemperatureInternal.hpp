#pragma once

#include "thermodynamics/schema/BoundComponent.hpp"
#include "thermodynamics/schema/MaterialEquationOfState.hpp"
#include "thermodynamics/schema/MeltingInterval.hpp"

#include <span>
#include <utility>

namespace derivean::simulation::thermodynamics::detail {

[[nodiscard]] MeltingInterval computeMeltingInterval(const MaterialEquationOfState& equation,
                                                     double pressurePascals) noexcept;

[[nodiscard]] MeltingInterval computeZeroPressureMeltingInterval(const MaterialEquationOfState& equation) noexcept;

[[nodiscard]] double solveSingleComponentTemperature(const BoundComponent& item, const MeltingInterval& interval,
                                                     double internalEnergyJoules) noexcept;

[[nodiscard]] double solvePureSolidTemperature(std::span<const BoundComponent> items, double baseHeatCapacity,
                                               double minimumSolidusKelvin, double internalEnergyJoules) noexcept;

[[nodiscard]] double solvePureLiquidTemperature(std::span<const BoundComponent> items, double baseHeatCapacity,
                                                double fullLatentHeat, double maximumLiquidusKelvin,
                                                double internalEnergyJoules) noexcept;

[[nodiscard]] double solveMultiComponentTemperature(std::span<const BoundComponent> items,
                                                    std::span<const MeltingInterval> intervals,
                                                    std::span<double> breakpoints, double minimumSolidusKelvin,
                                                    double maximumLiquidusKelvin, double baseHeatCapacity,
                                                    double fullLatentHeat, double internalEnergyJoules);

[[nodiscard]] std::pair<double, double> evaluateVolumeAndPressureDerivativeAtTemperature(
    std::span<const BoundComponent> items, std::span<const MeltingInterval> intervals, double pressurePascals,
    double temperatureKelvin) noexcept;

} // namespace derivean::simulation::thermodynamics::detail
