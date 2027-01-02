#pragma once

#include "column-atmosphere/schema/ColumnCrustThermalCapacity.hpp"
#include "column-atmosphere/schema/GlobalColumnSurfaceSummary.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <cstddef>
#include <span>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnAtmosphere {

[[nodiscard]] ColumnCrustThermalCapacity computeColumnCrustThermalCapacity(const planetColumns::PlanetColumns& columns,
                                                                           std::size_t columnIndex) noexcept;

[[nodiscard]] GlobalColumnSurfaceSummary summarizeGlobalSurfaceColumns(const planetColumns::PlanetColumns& columns,
                                                                       core::WorkQueue* workQueue);

// Conservatively deposits or withdraws global basalt mass [kg] (positive = silicate rain onto crust; negative =
// silicate vaporization from crust) and returns the exact signed mass actually applied across all columns.
double transferGlobalCrustBasaltMass(planetColumns::PlanetColumns& columns, double signedBasaltMassDeltaKilograms,
                                     double totalSolidAngle, double totalBasaltMassKilograms,
                                     core::WorkQueue* workQueue);

// Conservatively deposits or withdraws per-column basalt mass [kg] weighted by columnWeights (positive = silicate rain
// onto cooler sub-saturation columns; negative = silicate vaporization strictly from hot/molten basalt columns, capped
// per column by optional perColumnMaximumRemovalKilograms in addition to maximumSilicateVaporCrustMassFraction).
// Optionally records the exact signed per-column basalt delta [kg] for localized enthalpy coupling.
double transferWeightedCrustBasaltMass(planetColumns::PlanetColumns& columns, double signedBasaltMassDeltaKilograms,
                                       std::span<const double> columnWeights, core::WorkQueue* workQueue = nullptr,
                                       std::vector<double>* appliedMassDeltaPerColumnOut = nullptr,
                                       std::span<const double> perColumnMaximumRemovalKilograms = {});

void refreshColumnCrustTemperatureAfterEnergyTransfer(planetColumns::PlanetColumns& columns, std::size_t columnIndex,
                                                      double previousCrustTemperatureKelvin) noexcept;

[[nodiscard]] double computeAvailableColumnCrustWithdrawalJoules(
    const planetColumns::PlanetColumns& columns, std::size_t columnIndex,
    const ColumnCrustThermalCapacity& columnCapacity) noexcept;

// Conservatively transfers signed thermal/latent energy [J] from volatile/atmosphere reservoir into crustal columns
// strictly proportional to each column's effective crust heat capacity with exact CMB-floor water-filling clamping.
double transferGlobalCrustThermalEnergy(planetColumns::PlanetColumns& columns, double signedEnergyIntoCrustJoules,
                                        core::WorkQueue* workQueue = nullptr);

// Conservatively transfers signed thermal/latent energy [J] strictly across columns with positive weight in
// columnWeights (zero-weight columns remain bitwise untouched) with exact CMB-floor water-filling clamping.
double transferWeightedCrustThermalEnergy(planetColumns::PlanetColumns& columns, double signedEnergyIntoCrustJoules,
                                          std::span<const double> columnWeights, core::WorkQueue* workQueue = nullptr);

// Conservatively transfers per-column signed thermal/latent energy [J] strictly locally into each column (zero-delta
// columns remain bitwise untouched; negative deltas clamp at each column's own CMB internal-energy floor without
// drawing from other columns). Returns the exact compensated total applied signed energy [J].
double transferLocalColumnCrustThermalEnergy(planetColumns::PlanetColumns& columns,
                                             std::span<const double> desiredEnergyIntoColumnJoules,
                                             core::WorkQueue* workQueue = nullptr);

void refreshColumnMantleTemperatureAfterEnergyTransfer(planetColumns::PlanetColumns& columns,
                                                       std::size_t columnIndex) noexcept;

// Conservatively transfers signed thermal/exsolution energy [J] from mantle-dissolved volatile reservoirs into mantle
// columns and re-inverts mantle temperature with 3 GPa fusion latent heat.
double transferGlobalMantleThermalEnergy(planetColumns::PlanetColumns& columns, double signedEnergyIntoMantleJoules,
                                         double totalSolidAngle, double totalMantleEnergyJoules,
                                         core::WorkQueue* workQueue);

// Runs exact coupled Dalton H2O/silicate phase + crust latent-heat closure and refreshes derived hydrostatic/radiative
// atmospheric state. Returns exact net evaporated surface water mass [kg] (>= 0.0).
double closeSurfaceWaterVaporEquilibrium(planetColumns::PlanetColumns& columns, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::columnAtmosphere
