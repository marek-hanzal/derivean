#include "thermal-evolution/fn/ComputeRadiogenicHeating.hpp"

#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <format>
#include <numbers>

namespace derivean::simulation::thermalEvolution {
namespace {

constexpr std::size_t radiogenicDirectLookupSize = 64U;
constexpr std::size_t radiogenicChunkSize = 2048U;

std::expected<std::vector<double>, std::string> accumulatePerCellSpecificQuantity(
    const world::MaterialFields& fields, std::span<const thermodynamics::ComponentLaw> laws,
    std::span<const double> specificValuesByLaw, const char* contextLabel, core::WorkQueue* workQueue) {
    const std::size_t totalCells = world::cellCount(fields);
    std::vector<double> cellTotals(totalCells, 0.0);

    std::array<double, radiogenicDirectLookupSize> directSpecificValues{};
    std::array<std::uint8_t, radiogenicDirectLookupSize> directKeyPresent{};
    for (std::size_t lawIndex = 0U; lawIndex < laws.size(); ++lawIndex) {
        const std::uint32_t component = laws[lawIndex].component;
        if (component < radiogenicDirectLookupSize) {
            directSpecificValues[component] = specificValuesByLaw[lawIndex];
            directKeyPresent[component] = 1U;
        }
    }

    std::atomic<std::size_t> firstFailedCell{totalCells};
    std::atomic<std::uint32_t> missingComponentKey{0U};

    const auto accumulateRange = [&](std::size_t beginCell, std::size_t endCell) noexcept {
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            if (cellIndex >= firstFailedCell.load(std::memory_order_relaxed)) {
                return;
            }
            world::CompensatedSum cellSum{};
            for (const auto& entry : world::componentsAt(fields, cellIndex)) {
                if (entry.kilograms == 0.0) {
                    continue;
                }
                double specificValue = 0.0;
                bool matched = false;
                if (entry.component < radiogenicDirectLookupSize && directKeyPresent[entry.component] != 0U) {
                    specificValue = directSpecificValues[entry.component];
                    matched = true;
                } else {
                    for (std::size_t lawIndex = 0U; lawIndex < laws.size(); ++lawIndex) {
                        if (laws[lawIndex].component == entry.component) {
                            specificValue = specificValuesByLaw[lawIndex];
                            matched = true;
                            break;
                        }
                    }
                }
                if (!matched) {
                    std::size_t expected = firstFailedCell.load(std::memory_order_relaxed);
                    while (cellIndex < expected &&
                           !firstFailedCell.compare_exchange_weak(expected, cellIndex, std::memory_order_relaxed)) {
                    }
                    if (cellIndex == firstFailedCell.load(std::memory_order_relaxed)) {
                        missingComponentKey.store(entry.component, std::memory_order_relaxed);
                    }
                    return;
                }
                world::accumulate(cellSum, entry.kilograms * specificValue);
            }
            cellTotals[cellIndex] = world::combined(cellSum);
        }
    };

    if (workQueue != nullptr && totalCells >= 2U * radiogenicChunkSize) {
        const std::size_t chunkCount = (totalCells + radiogenicChunkSize - 1U) / radiogenicChunkSize;
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) noexcept {
            const std::size_t begin = chunkIndex * radiogenicChunkSize;
            const std::size_t end = std::min(begin + radiogenicChunkSize, totalCells);
            accumulateRange(begin, end);
        });
    } else {
        accumulateRange(0U, totalCells);
    }

    if (firstFailedCell.load(std::memory_order_relaxed) < totalCells) {
        return std::unexpected(std::format("Missing component law {} while evaluating {}",
                                           missingComponentKey.load(std::memory_order_relaxed), contextLabel));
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
    double intervalBeginSeconds, double intervalDurationSeconds, core::WorkQueue* workQueue) {
    if (!std::isfinite(intervalBeginSeconds) || !std::isfinite(intervalDurationSeconds) ||
        intervalDurationSeconds < 0.0) {
        return std::unexpected("Radiogenic heating requires finite interval time and nonnegative duration");
    }
    std::vector<double> specificEnergiesByLaw(laws.size(), 0.0);
    for (std::size_t lawIndex = 0U; lawIndex < laws.size(); ++lawIndex) {
        specificEnergiesByLaw[lawIndex] = computeComponentRadiogenicEnergyJoulesPerKilogram(
            laws[lawIndex].equationOfState, intervalBeginSeconds, intervalDurationSeconds);
    }
    return accumulatePerCellSpecificQuantity(fields, laws, specificEnergiesByLaw, "radiogenic heating", workQueue);
}

std::expected<std::vector<double>, std::string> computeCellRadiogenicPowersWatts(
    const world::MaterialFields& fields, std::span<const thermodynamics::ComponentLaw> laws, double elapsedSeconds,
    core::WorkQueue* workQueue) {
    if (!std::isfinite(elapsedSeconds)) {
        return std::unexpected("Radiogenic heating power requires finite elapsed seconds");
    }
    std::vector<double> specificPowersByLaw(laws.size(), 0.0);
    for (std::size_t lawIndex = 0U; lawIndex < laws.size(); ++lawIndex) {
        specificPowersByLaw[lawIndex] =
            computeComponentRadiogenicPowerWattsPerKilogram(laws[lawIndex].equationOfState, elapsedSeconds);
    }
    return accumulatePerCellSpecificQuantity(fields, laws, specificPowersByLaw, "radiogenic power", workQueue);
}

} // namespace derivean::simulation::thermalEvolution
