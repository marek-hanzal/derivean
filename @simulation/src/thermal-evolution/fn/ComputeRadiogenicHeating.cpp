#include "thermal-evolution/fn/ComputeRadiogenicHeating.hpp"

#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"

#include <cmath>
#include <format>
#include <numbers>

namespace derivean::simulation::thermalEvolution {
namespace {

std::expected<std::vector<double>, std::string> accumulatePerCellSpecificQuantity(
    const world::MaterialFields& fields, std::span<const thermodynamics::ComponentLaw> laws,
    std::span<const double> specificValuesByLaw, const char* contextLabel) {
    const std::size_t totalCells = world::cellCount(fields);
    std::vector<double> cellTotals(totalCells, 0.0);
    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        world::CompensatedSum cellSum{};
        for (const auto& entry : world::componentsAt(fields, cellIndex)) {
            if (entry.kilograms == 0.0) {
                continue;
            }
            bool matched = false;
            for (std::size_t lawIndex = 0U; lawIndex < laws.size(); ++lawIndex) {
                if (laws[lawIndex].component == entry.component) {
                    world::accumulate(cellSum, entry.kilograms * specificValuesByLaw[lawIndex]);
                    matched = true;
                    break;
                }
            }
            if (!matched) {
                return std::unexpected(
                    std::format("Missing component law {} while evaluating {}", entry.component, contextLabel));
            }
        }
        cellTotals[cellIndex] = world::combined(cellSum);
    }
    return cellTotals;
}

} // namespace

double computeIsotopeSpecificEnergyJoulesPerKilogram(const thermodynamics::RadiogenicIsotope& isotope,
                                                     double referenceAgeSeconds, double intervalBeginSeconds,
                                                     double intervalDurationSeconds) noexcept {
    if (!(isotope.presentHeatProductionWattsPerKilogram > 0.0) || !(isotope.halfLifeSeconds > 0.0) ||
        !(intervalDurationSeconds > 0.0)) {
        return 0.0;
    }
    const double decayConstantPerSecond = std::numbers::ln2 / isotope.halfLifeSeconds;
    // Analytic integral:
    //   int_{t0}^{t1} H(t_ref) * exp(lambda * (t_ref - t)) dt
    //     = (H(t_ref) / lambda) * exp(lambda * (t_ref - t0)) * (-expm1(-lambda * (t1 - t0)))
    // Avoids cancellation for short intervals (1 s) and avoids overflow for gigayear intervals.
    const double initialRateFactor = std::exp(decayConstantPerSecond * (referenceAgeSeconds - intervalBeginSeconds));
    const double decayIntegralFactor = -std::expm1(-decayConstantPerSecond * intervalDurationSeconds);
    return (isotope.presentHeatProductionWattsPerKilogram / decayConstantPerSecond) * initialRateFactor *
           decayIntegralFactor;
}

double computeComponentRadiogenicPowerWattsPerKilogram(const thermodynamics::MaterialEquationOfState& equation,
                                                       double elapsedSeconds) noexcept {
    world::CompensatedSum specificPower{};
    for (const auto& isotope : equation.radiogenicIsotopes) {
        if (!(isotope.presentHeatProductionWattsPerKilogram > 0.0) || !(isotope.halfLifeSeconds > 0.0)) {
            continue;
        }
        const double decayConstantPerSecond = std::numbers::ln2 / isotope.halfLifeSeconds;
        const double rate =
            isotope.presentHeatProductionWattsPerKilogram *
            std::exp(decayConstantPerSecond * (equation.radiogenicReferenceAgeSeconds - elapsedSeconds));
        world::accumulate(specificPower, rate);
    }
    return world::combined(specificPower);
}

double computeComponentRadiogenicEnergyJoulesPerKilogram(const thermodynamics::MaterialEquationOfState& equation,
                                                         double intervalBeginSeconds,
                                                         double intervalDurationSeconds) noexcept {
    world::CompensatedSum specificEnergy{};
    for (const auto& isotope : equation.radiogenicIsotopes) {
        world::accumulate(specificEnergy,
                          computeIsotopeSpecificEnergyJoulesPerKilogram(isotope, equation.radiogenicReferenceAgeSeconds,
                                                                        intervalBeginSeconds, intervalDurationSeconds));
    }
    return world::combined(specificEnergy);
}

std::expected<std::vector<double>, std::string> computeCellRadiogenicEnergiesJoules(
    const world::MaterialFields& fields, std::span<const thermodynamics::ComponentLaw> laws,
    double intervalBeginSeconds, double intervalDurationSeconds) {
    if (!std::isfinite(intervalBeginSeconds) || !std::isfinite(intervalDurationSeconds) ||
        intervalDurationSeconds < 0.0) {
        return std::unexpected("Radiogenic heating requires finite interval time and nonnegative duration");
    }
    std::vector<double> specificEnergiesByLaw(laws.size(), 0.0);
    for (std::size_t lawIndex = 0U; lawIndex < laws.size(); ++lawIndex) {
        specificEnergiesByLaw[lawIndex] = computeComponentRadiogenicEnergyJoulesPerKilogram(
            laws[lawIndex].equationOfState, intervalBeginSeconds, intervalDurationSeconds);
    }
    return accumulatePerCellSpecificQuantity(fields, laws, specificEnergiesByLaw, "radiogenic heating");
}

std::expected<std::vector<double>, std::string> computeCellRadiogenicPowersWatts(
    const world::MaterialFields& fields, std::span<const thermodynamics::ComponentLaw> laws, double elapsedSeconds) {
    if (!std::isfinite(elapsedSeconds)) {
        return std::unexpected("Radiogenic heating power requires finite elapsed seconds");
    }
    std::vector<double> specificPowersByLaw(laws.size(), 0.0);
    for (std::size_t lawIndex = 0U; lawIndex < laws.size(); ++lawIndex) {
        specificPowersByLaw[lawIndex] =
            computeComponentRadiogenicPowerWattsPerKilogram(laws[lawIndex].equationOfState, elapsedSeconds);
    }
    return accumulatePerCellSpecificQuantity(fields, laws, specificPowersByLaw, "radiogenic power");
}

} // namespace derivean::simulation::thermalEvolution
