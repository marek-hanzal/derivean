#pragma once

#include "matter/schema/MaterialFields.hpp"
#include "thermal-evolution/schema/CellRadiogenicModel.hpp"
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

// Per-cell instantaneous radiogenic heating power at elapsedSeconds in W (conserving total chemical-family
// radiogenic inventory via depleted-mantle mass balance; Lyubetskaya & Korenaga 2007).
[[nodiscard]] std::expected<std::vector<double>, std::string> computeCellRadiogenicPowersWatts(
    const world::MaterialFields& fields, std::span<const thermodynamics::ComponentLaw> laws, double elapsedSeconds,
    core::WorkQueue* workQueue = nullptr);

// Per-cell conserved reference-age radiogenic power [W] (evaluated at each species' radiogenicReferenceAgeSeconds).
// Total planetary sum is invariant across differentiation, metamorphism, advection, and 2D->3D crustal sync.
[[nodiscard]] std::expected<std::vector<double>, std::string> computeCellReferenceRadiogenicPowersWatts(
    const world::MaterialFields& fields, std::span<const thermodynamics::ComponentLaw> laws,
    core::WorkQueue* workQueue = nullptr);

// Precomputes per-cell radiogenic power decomposed by distinct isotope decay mode at intervalBeginSeconds.
[[nodiscard]] std::expected<CellRadiogenicModel, std::string> buildCellRadiogenicModel(
    const world::MaterialFields& fields, std::span<const thermodynamics::ComponentLaw> laws,
    double intervalBeginSeconds, core::WorkQueue* workQueue = nullptr);

// Evaluates instantaneous per-cell radiogenic power [W] at intervalBeginSeconds + elapsedOffsetSeconds.
void evaluateRadiogenicPowersAtOffset(const CellRadiogenicModel& model, double elapsedOffsetSeconds,
                                      std::vector<double>& powersOutWatts, core::WorkQueue* workQueue = nullptr);

// Evaluates exact analytic per-cell radiogenic energy [J] over [begin + offset, begin + offset + duration].
void evaluateRadiogenicEnergiesOverSubstep(const CellRadiogenicModel& model, double elapsedOffsetSeconds,
                                           double substepDurationSeconds, std::vector<double>& energiesOutJoules,
                                           core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::thermalEvolution
