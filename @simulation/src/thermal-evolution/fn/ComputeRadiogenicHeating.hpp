#pragma once

#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"
#include "thermodynamics/schema/MaterialEquationOfState.hpp"
#include "thermodynamics/schema/RadiogenicIsotope.hpp"

#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::thermalEvolution {

// Exact analytic time integral of specific radiogenic energy released per unit host-component mass
// over [intervalBeginSeconds, intervalBeginSeconds + intervalDurationSeconds] in J/kg.
[[nodiscard]] double computeIsotopeSpecificEnergyJoulesPerKilogram(const thermodynamics::RadiogenicIsotope& isotope,
                                                                   double referenceAgeSeconds,
                                                                   double intervalBeginSeconds,
                                                                   double intervalDurationSeconds) noexcept;

// Instantaneous specific radiogenic heating power at elapsedSeconds in W/kg.
[[nodiscard]] double computeComponentRadiogenicPowerWattsPerKilogram(
    const thermodynamics::MaterialEquationOfState& equation, double elapsedSeconds) noexcept;

// Exact analytic specific radiogenic energy released by one component over [begin, begin + duration] in J/kg.
[[nodiscard]] double computeComponentRadiogenicEnergyJoulesPerKilogram(
    const thermodynamics::MaterialEquationOfState& equation, double intervalBeginSeconds,
    double intervalDurationSeconds) noexcept;

// Per-cell exact analytic radiogenic energy deposited over [begin, begin + duration] in J.
[[nodiscard]] std::expected<std::vector<double>, std::string> computeCellRadiogenicEnergiesJoules(
    const world::MaterialFields& fields, std::span<const thermodynamics::ComponentLaw> laws,
    double intervalBeginSeconds, double intervalDurationSeconds, core::WorkQueue* workQueue = nullptr);

// Per-cell instantaneous radiogenic heating power at elapsedSeconds in W.
[[nodiscard]] std::expected<std::vector<double>, std::string> computeCellRadiogenicPowersWatts(
    const world::MaterialFields& fields, std::span<const thermodynamics::ComponentLaw> laws, double elapsedSeconds,
    core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::thermalEvolution
