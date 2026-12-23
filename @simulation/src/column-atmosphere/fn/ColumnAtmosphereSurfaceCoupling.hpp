#pragma once

#include "column-atmosphere/schema/ColumnCrustThermalCapacity.hpp"
#include "column-atmosphere/schema/GlobalColumnSurfaceSummary.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstddef>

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

void refreshColumnCrustTemperatureAfterEnergyTransfer(planetColumns::PlanetColumns& columns, std::size_t columnIndex,
                                                      double previousCrustTemperatureKelvin) noexcept;

[[nodiscard]] double computeAvailableColumnCrustWithdrawalJoules(
    const planetColumns::PlanetColumns& columns, std::size_t columnIndex,
    const ColumnCrustThermalCapacity& columnCapacity) noexcept;

// Conservatively transfers signed thermal/latent energy [J] from volatile/atmosphere reservoir into crustal columns
// strictly proportional to each column's effective crust heat capacity with exact CMB-floor water-filling clamping.
double transferGlobalCrustThermalEnergy(planetColumns::PlanetColumns& columns, double signedEnergyIntoCrustJoules,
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
