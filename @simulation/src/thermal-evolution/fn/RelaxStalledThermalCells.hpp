#pragma once

#include "matter/schema/MaterialFields.hpp"
#include "thermal-evolution/fn/EvaluateCellEnergyModel.hpp"
#include "thermal-evolution/schema/ConductanceNetwork.hpp"
#include "thermal-evolution/schema/SurfaceLidModel.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"

#include <cstddef>
#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::thermalEvolution {

// Performs one deterministic safeguarded 1D Newton-bisection Gauss-Seidel sweep over cells whose
// scaled Backward Euler residual exceeds residualThreshold. Because every cell's diagonal thermal
// equation (internal energy + surface emission + conduction) is strictly monotone in temperature,
// this resolves sharp solidus/liquidus and surface-lid inflection transitions without oscillation.
bool relaxStalledThermalCells(const ConductanceNetwork& network, const CellCaloricTable& caloricTable,
                              const SurfaceLidModel& surfaceLidModel, std::span<const double> initialEnergiesJoules,
                              std::span<const double> radiogenicEnergiesJoules,
                              std::span<const double> solarPowersWatts, std::span<const double> cellEnergyScalesJoules,
                              std::span<const double> residualJoules, double substepSeconds,
                              double spaceTemperatureFourth, double minimumTemperatureFloorKelvin,
                              double residualThreshold, std::span<double> trialTemperaturesKelvin) noexcept;

// Refreshes pressure-dependent solidus/liquidus caloric bands for cells whose temperature moved
// across a melting band so Backward Euler internal energies match full EOS pressure recovery.
bool refreshMeltingBandPressures(const world::MaterialFields& fields,
                                 std::span<const thermodynamics::ComponentLaw> laws,
                                 std::span<const double> previousTemperaturesKelvin,
                                 std::span<const double> solvedTemperaturesKelvin, CellCaloricTable& caloricTable,
                                 std::vector<double>& pressuresPascals, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::thermalEvolution
