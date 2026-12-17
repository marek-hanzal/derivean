#pragma once

#include "matter/schema/MaterialFields.hpp"
#include "sample-time/schema/ExactSeconds.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include "thermal-evolution/schema/CellThermalProperties.hpp"
#include "thermal-evolution/schema/SurfaceLidModel.hpp"
#include "thermal-evolution/schema/ThermalStepConfiguration.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

#include <cstddef>
#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::thermalEvolution {

[[nodiscard]] constexpr double fourthPower(double value) noexcept {
    const double squared = value * value;
    return squared * squared;
}

struct SurfaceLidObservableSummary {
    double meanSkinTemperatureKelvin = 0.0;
    double equatorSkinTemperatureKelvin = 0.0;
    double poleSkinTemperatureKelvin = 0.0;
    double meanConductiveHeatFluxWattsPerSquareMeter = 0.0;
};

// Builds per-cell radiative and Stefan-integral conductive boundary-layer parameters from committed cell geometry,
// pressures, and 100% data-driven component laws (Turcotte & Schubert 2014 Ch. 4; Solomatov 2000; Elkins-Tanton 2008).
[[nodiscard]] SurfaceLidModel buildSurfaceLidModel(const world::MaterialFields& fields,
                                                   std::span<const thermodynamics::ThermodynamicState> states,
                                                   std::span<const thermodynamics::ComponentLaw> laws,
                                                   std::span<const CellThermalProperties> cellProperties,
                                                   const ThermalStepConfiguration& configuration,
                                                   core::WorkQueue* workQueue = nullptr);

// Solves the exact conservative local skin flux balance at the radiating outer surface:
//   G_lid(T_cell, phi_liq) * (T_cell - T_skin) + P_solar = R * (T_skin^4 - T_space^4)
// and returns T_skin, emitted power P_emit = R * (T_skin^4 - T_space^4), and exact d(P_emit)/d(T_cell) >= 0.
[[nodiscard]] SurfaceLidBalance evaluateSurfaceLidBalance(const SurfaceLidModel& model, std::size_t cellIndex,
                                                          double cellTemperatureKelvin, double liquidMassFraction,
                                                          double liquidMassFractionDerivativePerKelvin,
                                                          double solarPowerWatts,
                                                          double spaceTemperatureFourth) noexcept;

// Computes area-weighted planetary surface skin temperatures and conductive geothermal heat flux from final states.
[[nodiscard]] SurfaceLidObservableSummary summarizeSurfaceLidObservables(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    const SurfaceLidModel& model, std::span<const double> solarPowersWatts, double spaceTemperatureFourth,
    core::WorkQueue* workQueue = nullptr) noexcept;

// Computes authoritative per-column radiative equilibrium surface skin temperatures [K] across sampleInterval
// strictly matching the emitted radiative flux F_rad = emissivity * sigma * (T_skin^4 - T_space^4).
[[nodiscard]] std::vector<double> computeColumnRadiatingSurfaceTemperaturesKelvin(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const thermodynamics::ComponentLaw> laws, const time::PhysicalInterval& sampleInterval,
    const ThermalStepConfiguration& configuration, core::WorkQueue* workQueue = nullptr);

// Convenience overload defaulting to an annual orbit-averaged sample interval at elapsedSeconds.
[[nodiscard]] std::vector<double> computeColumnRadiatingSurfaceTemperaturesKelvin(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const thermodynamics::ComponentLaw> laws, time::ExactSeconds elapsedSeconds,
    const ThermalStepConfiguration& configuration, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::thermalEvolution
