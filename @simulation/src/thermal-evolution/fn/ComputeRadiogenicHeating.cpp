// Cohesive radiogenic heat-source calculator (~309 lines): builds per-cell isotope decay models once per
// thermal step and integrates exact analytical exponential decay over each substep interval.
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

struct RadiogenicLawLookup {
    std::array<std::size_t, radiogenicDirectLookupSize> directLawIndex{};
    std::array<std::uint8_t, radiogenicDirectLookupSize> directKeyPresent{};
    std::span<const thermodynamics::ComponentLaw> laws;

    explicit RadiogenicLawLookup(std::span<const thermodynamics::ComponentLaw> inputLaws) noexcept : laws(inputLaws) {
        for (std::size_t lawIndex = 0U; lawIndex < laws.size(); ++lawIndex) {
            const std::uint32_t component = laws[lawIndex].component;
            if (component < radiogenicDirectLookupSize) {
                directLawIndex[component] = lawIndex;
                directKeyPresent[component] = 1U;
            }
        }
    }

    [[nodiscard]] std::size_t findLawIndex(std::uint32_t componentKey) const noexcept {
        if (componentKey < radiogenicDirectLookupSize && directKeyPresent[componentKey] != 0U) {
            return directLawIndex[componentKey];
        }
        for (std::size_t lawIndex = 0U; lawIndex < laws.size(); ++lawIndex) {
            if (laws[lawIndex].component == componentKey) {
                return lawIndex;
            }
        }
        return laws.size();
    }
};

template <typename Callback>
void dispatchRadiogenicCells(std::size_t totalCells, core::WorkQueue* workQueue, Callback&& callback) {
    if (workQueue != nullptr && totalCells >= 2U * radiogenicChunkSize) {
        const std::size_t chunkCount = (totalCells + radiogenicChunkSize - 1U) / radiogenicChunkSize;
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) noexcept {
            const std::size_t begin = chunkIndex * radiogenicChunkSize;
            const std::size_t end = std::min(begin + radiogenicChunkSize, totalCells);
            callback(begin, end);
        });
    } else {
        callback(0U, totalCells);
    }
}

void recordFirstMissingLaw(std::atomic<std::size_t>& firstFailedCell, std::atomic<std::uint32_t>& missingComponentKey,
                           std::size_t cellIndex, std::uint32_t componentKey) noexcept {
    std::size_t expected = firstFailedCell.load(std::memory_order_relaxed);
    while (cellIndex < expected &&
           !firstFailedCell.compare_exchange_weak(expected, cellIndex, std::memory_order_relaxed)) {
    }
    if (cellIndex == firstFailedCell.load(std::memory_order_relaxed)) {
        missingComponentKey.store(componentKey, std::memory_order_relaxed);
    }
}

std::expected<std::vector<double>, std::string> accumulatePerCellSpecificQuantity(
    const world::MaterialFields& fields, std::span<const thermodynamics::ComponentLaw> laws,
    std::span<const double> specificValuesByLaw, const char* contextLabel, core::WorkQueue* workQueue) {
    const std::size_t totalCells = world::cellCount(fields);
    std::vector<double> cellTotals(totalCells, 0.0);
    const RadiogenicLawLookup lookup{laws};
    std::atomic<std::size_t> firstFailedCell{totalCells};
    std::atomic<std::uint32_t> missingComponentKey{0U};

    dispatchRadiogenicCells(totalCells, workQueue, [&](std::size_t beginCell, std::size_t endCell) noexcept {
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            if (cellIndex >= firstFailedCell.load(std::memory_order_relaxed)) {
                return;
            }
            world::CompensatedSum cellSum{};
            for (const auto& entry : world::componentsAt(fields, cellIndex)) {
                if (entry.kilograms == 0.0) {
                    continue;
                }
                const std::size_t lawIndex = lookup.findLawIndex(entry.component);
                if (lawIndex == laws.size()) {
                    recordFirstMissingLaw(firstFailedCell, missingComponentKey, cellIndex, entry.component);
                    return;
                }
                world::accumulate(cellSum, entry.kilograms * specificValuesByLaw[lawIndex]);
            }
            cellTotals[cellIndex] = world::combined(cellSum);
        }
    });

    if (firstFailedCell.load(std::memory_order_relaxed) < totalCells) {
        return std::unexpected(std::format("Missing component law {} while evaluating {}",
                                           missingComponentKey.load(std::memory_order_relaxed), contextLabel));
    }
    return cellTotals;
}

void combineRadiogenicModes(const CellRadiogenicModel& model, std::span<const double> modeMultipliers,
                            std::vector<double>& outputValues, core::WorkQueue* workQueue) {
    const std::size_t totalCells = model.cellCount;
    const std::size_t modeCount = modeMultipliers.size();
    outputValues.resize(totalCells);
    if (modeCount == 0U) {
        std::ranges::fill(outputValues, 0.0);
        return;
    }
    dispatchRadiogenicCells(totalCells, workQueue, [&](std::size_t beginCell, std::size_t endCell) noexcept {
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            double total = 0.0;
            for (std::size_t modeIndex = 0U; modeIndex < modeCount; ++modeIndex) {
                total +=
                    model.modePowersAtReferenceWatts[modeIndex * totalCells + cellIndex] * modeMultipliers[modeIndex];
            }
            outputValues[cellIndex] = total;
        }
    });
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

std::expected<CellRadiogenicModel, std::string> buildCellRadiogenicModel(
    const world::MaterialFields& fields, std::span<const thermodynamics::ComponentLaw> laws,
    double intervalBeginSeconds, core::WorkQueue* workQueue) {
    if (!std::isfinite(intervalBeginSeconds)) {
        return std::unexpected("Radiogenic heating model requires finite interval begin seconds");
    }
    const std::size_t totalCells = world::cellCount(fields);
    CellRadiogenicModel model{};
    model.cellCount = totalCells;

    std::vector<double> decayConstants;
    for (const auto& law : laws) {
        for (const auto& isotope : law.equationOfState.radiogenicIsotopes) {
            if (!(isotope.presentHeatProductionWattsPerKilogram > 0.0) || !(isotope.halfLifeSeconds > 0.0)) {
                continue;
            }
            const double decayConstant = std::numbers::ln2 / isotope.halfLifeSeconds;
            if (std::ranges::find(decayConstants, decayConstant) == decayConstants.end()) {
                decayConstants.push_back(decayConstant);
            }
        }
    }

    const std::size_t modeCount = decayConstants.size();
    model.decayConstantsPerSecond = std::move(decayConstants);
    model.modePowersAtReferenceWatts.assign(modeCount * totalCells, 0.0);

    std::vector<double> specificModePowerByLaw(laws.size() * modeCount, 0.0);
    for (std::size_t lawIndex = 0U; lawIndex < laws.size(); ++lawIndex) {
        const auto& equation = laws[lawIndex].equationOfState;
        for (const auto& isotope : equation.radiogenicIsotopes) {
            if (!(isotope.presentHeatProductionWattsPerKilogram > 0.0) || !(isotope.halfLifeSeconds > 0.0)) {
                continue;
            }
            const double decayConstant = std::numbers::ln2 / isotope.halfLifeSeconds;
            const auto iterator = std::ranges::find(model.decayConstantsPerSecond, decayConstant);
            const std::size_t modeIndex = static_cast<std::size_t>(iterator - model.decayConstantsPerSecond.begin());
            const double powerPerKilogram =
                isotope.presentHeatProductionWattsPerKilogram *
                std::exp(decayConstant * (equation.radiogenicReferenceAgeSeconds - intervalBeginSeconds));
            specificModePowerByLaw[lawIndex * modeCount + modeIndex] += powerPerKilogram;
        }
    }

    const RadiogenicLawLookup lookup{laws};
    std::atomic<std::size_t> firstFailedCell{totalCells};
    std::atomic<std::uint32_t> missingComponentKey{0U};
    dispatchRadiogenicCells(totalCells, workQueue, [&](std::size_t beginCell, std::size_t endCell) noexcept {
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            if (cellIndex >= firstFailedCell.load(std::memory_order_relaxed)) {
                return;
            }
            for (const auto& entry : world::componentsAt(fields, cellIndex)) {
                if (entry.kilograms == 0.0) {
                    continue;
                }
                const std::size_t matchedLawIndex = lookup.findLawIndex(entry.component);
                if (matchedLawIndex == laws.size()) {
                    recordFirstMissingLaw(firstFailedCell, missingComponentKey, cellIndex, entry.component);
                    return;
                }
                const double* lawModePowers = specificModePowerByLaw.data() + matchedLawIndex * modeCount;
                for (std::size_t modeIndex = 0U; modeIndex < modeCount; ++modeIndex) {
                    model.modePowersAtReferenceWatts[modeIndex * totalCells + cellIndex] +=
                        entry.kilograms * lawModePowers[modeIndex];
                }
            }
        }
    });

    if (firstFailedCell.load(std::memory_order_relaxed) < totalCells) {
        return std::unexpected(std::format("Missing component law {} while evaluating radiogenic heating",
                                           missingComponentKey.load(std::memory_order_relaxed)));
    }
    return model;
}

void evaluateRadiogenicPowersAtOffset(const CellRadiogenicModel& model, double elapsedOffsetSeconds,
                                      std::vector<double>& powersOutWatts, core::WorkQueue* workQueue) {
    const std::size_t modeCount = model.decayConstantsPerSecond.size();
    std::vector<double> multipliers(modeCount, 0.0);
    for (std::size_t modeIndex = 0U; modeIndex < modeCount; ++modeIndex) {
        multipliers[modeIndex] = std::exp(-model.decayConstantsPerSecond[modeIndex] * elapsedOffsetSeconds);
    }
    combineRadiogenicModes(model, multipliers, powersOutWatts, workQueue);
}

void evaluateRadiogenicEnergiesOverSubstep(const CellRadiogenicModel& model, double elapsedOffsetSeconds,
                                           double substepDurationSeconds, std::vector<double>& energiesOutJoules,
                                           core::WorkQueue* workQueue) {
    const std::size_t modeCount = model.decayConstantsPerSecond.size();
    std::vector<double> multipliers(modeCount, 0.0);
    if (substepDurationSeconds > 0.0) {
        for (std::size_t modeIndex = 0U; modeIndex < modeCount; ++modeIndex) {
            const double decayConstant = model.decayConstantsPerSecond[modeIndex];
            const double decayFactor = std::exp(-decayConstant * elapsedOffsetSeconds);
            const double integralFactor = -std::expm1(-decayConstant * substepDurationSeconds);
            multipliers[modeIndex] = (decayFactor * integralFactor) / decayConstant;
        }
    }
    combineRadiogenicModes(model, multipliers, energiesOutJoules, workQueue);
}

} // namespace derivean::simulation::thermalEvolution
