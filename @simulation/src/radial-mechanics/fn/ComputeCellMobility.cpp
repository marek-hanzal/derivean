// Cohesive cell phase-mobility and effective-viscosity evaluator (357 lines): computes volume-weighted
// log-space shear viscosity and melt percolation mobility using Highway SIMD exponential batches (docs/credits.md).
#include "radial-mechanics/fn/ComputeCellMobility.hpp"

#include "radial-mechanics/constant/RadialMechanicsConstants.hpp"
#include "rheology/constant/RheologyConstants.hpp"
#include "rheology/fn/ShearViscosity.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/HighwayMathBatch.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <format>
#include <mutex>
#include <optional>
#include <vector>

namespace derivean::simulation::radialMechanics {
namespace {

constexpr std::size_t inlineMobilitySpeciesCapacity = 16U;

struct MobilityAccumulator {
    double totalVolumeCubicMeters = 0.0;
    double liquidVolumeCubicMeters = 0.0;
    double viscosityVolumeCubicMeters = 0.0;
    double weightedLogEffectiveViscosity = 0.0;
    double weightedPercolationThreshold = 0.0;
};

void accumulateSpeciesMobilityWithBounds(MobilityAccumulator& accumulator,
                                         const thermodynamics::MaterialEquationOfState& equation,
                                         double logLiquidReferenceViscosity, double logSolidReferenceViscosity,
                                         double clampedPressure, double temperatureKelvin, double solidusKelvin,
                                         double liquidusKelvin, double solidVolumeCubicMeters,
                                         double liquidVolumeCubicMeters) noexcept {
    const double speciesVolume = solidVolumeCubicMeters + liquidVolumeCubicMeters;
    accumulator.totalVolumeCubicMeters += speciesVolume;
    accumulator.liquidVolumeCubicMeters += liquidVolumeCubicMeters;

    if (!(equation.liquidViscosityPascalSeconds > 0.0) || !(equation.solidReferenceViscosityPascalSeconds > 0.0) ||
        !(speciesVolume > 0.0)) {
        return;
    }

    const double speciesLiquidFraction = std::clamp(liquidVolumeCubicMeters / speciesVolume, 0.0, 1.0);
    // Data-driven Karato & Wu (1993) pressure-temperature solid creep + Costa et al. (2009) phase transition
    // evaluated directly in log space without exp->log roundtrips.
    const double logSpeciesViscosity = rheology::computeLogEffectiveShearViscosityWithCachedLogs(
        rheology::ShearViscosityInputs{
            .temperatureKelvin = temperatureKelvin,
            .solidusTemperatureKelvin = solidusKelvin,
            .liquidusTemperatureKelvin = liquidusKelvin,
            .liquidFraction = speciesLiquidFraction,
            .liquidViscosityPascalSeconds = equation.liquidViscosityPascalSeconds,
            .solidReferenceViscosityPascalSeconds = equation.solidReferenceViscosityPascalSeconds,
            .meltPercolationThreshold = equation.meltPercolationThreshold,
            .pressurePascals = clampedPressure,
            .solidActivationEnergyJoulesPerMole = equation.solidActivationEnergyJoulesPerMole,
            .activationVolumeCubicMetersPerMole = equation.activationVolumeCubicMetersPerMole,
            .solidReferenceTemperatureKelvin = equation.solidReferenceTemperatureKelvin,
            .solidReferencePressurePascals = equation.solidReferencePressurePascals,
        },
        logLiquidReferenceViscosity, logSolidReferenceViscosity);
    if (!std::isfinite(logSpeciesViscosity)) {
        return;
    }

    accumulator.viscosityVolumeCubicMeters += speciesVolume;
    accumulator.weightedLogEffectiveViscosity += speciesVolume * logSpeciesViscosity;
    accumulator.weightedPercolationThreshold += speciesVolume * equation.meltPercolationThreshold;
}

void accumulateSpeciesRangeMobility(MobilityAccumulator& accumulator, std::span<const double> speciesMassesKilograms,
                                    std::span<const thermodynamics::MaterialEquationOfState* const> speciesEquations,
                                    std::span<const double> speciesLogLiquidViscosities,
                                    std::span<const double> speciesLogSolidReferenceViscosities, double pressurePascals,
                                    double temperatureKelvin,
                                    std::span<const PrecomputedSpeciesPressure> precomputedPressures,
                                    std::span<const double> speciesMeltingExpansionFactors) noexcept {
    const double clampedPressure = std::max(0.0, pressurePascals);
    const double clampedTemperature = std::max(0.0, temperatureKelvin);
    const std::size_t speciesCount = speciesMassesKilograms.size();
    const bool hasPrecomputed = precomputedPressures.size() == speciesCount;
    const bool hasCachedLogs = speciesLogLiquidViscosities.size() == speciesCount &&
                               speciesLogSolidReferenceViscosities.size() == speciesCount;
    const bool hasCachedMeltingFactors = speciesMeltingExpansionFactors.size() == speciesCount;

    alignas(64) std::array<double, inlineMobilitySpeciesCapacity> inlineExponents{};
    alignas(64) std::array<double, inlineMobilitySpeciesCapacity> inlineExponentialValues{};
    std::array<std::size_t, inlineMobilitySpeciesCapacity> inlineActiveIndices{};
    std::array<double, inlineMobilitySpeciesCapacity> inlineSolidus{};
    std::array<double, inlineMobilitySpeciesCapacity> inlineLiquidus{};
    std::array<double, inlineMobilitySpeciesCapacity> inlineLiquidFractions{};

    std::size_t activeCount = 0U;
    if (speciesCount <= inlineMobilitySpeciesCapacity) {
        for (std::size_t index = 0U; index < speciesCount; ++index) {
            const double massKilograms = speciesMassesKilograms[index];
            const auto* equation = speciesEquations[index];
            if (!(massKilograms > 0.0) || equation == nullptr) {
                continue;
            }
            double solidusKelvin = 0.0;
            double liquidusKelvin = 0.0;
            double compressionLogarithm = 0.0;
            if (hasPrecomputed) {
                solidusKelvin = precomputedPressures[index].solidusKelvin;
                liquidusKelvin = precomputedPressures[index].liquidusKelvin;
                compressionLogarithm = precomputedPressures[index].compressionLogarithm;
            } else {
                const auto bounds = thermodynamics::solidusAndLiquidusTemperaturesKelvin(*equation, clampedPressure);
                solidusKelvin = bounds.first;
                liquidusKelvin = bounds.second;
                compressionLogarithm = thermodynamics::compressionLogarithmAtPressure(*equation, clampedPressure);
            }
            const double liquidFraction =
                thermodynamics::liquidMassFraction(clampedTemperature, solidusKelvin, liquidusKelvin);
            const double thermalExponent = -equation->thermalExpansionCoefficientPerKelvin *
                                               (clampedTemperature - equation->referenceTemperatureKelvin) -
                                           equation->meltingExpansionFraction * liquidFraction;
            inlineActiveIndices[activeCount] = index;
            inlineSolidus[activeCount] = solidusKelvin;
            inlineLiquidus[activeCount] = liquidusKelvin;
            inlineLiquidFractions[activeCount] = liquidFraction;
            inlineExponents[activeCount] = compressionLogarithm + thermalExponent;
            ++activeCount;
        }
        thermodynamics::evaluateExponentialBatchHighway(inlineExponents.data(), inlineExponentialValues.data(),
                                                        activeCount);
        for (std::size_t slot = 0U; slot < activeCount; ++slot) {
            const std::size_t index = inlineActiveIndices[slot];
            const auto& equation = *speciesEquations[index];
            const double massKilograms = speciesMassesKilograms[index];
            const double liquidFraction = inlineLiquidFractions[slot];
            const double density = equation.referenceDensityKilogramsPerCubicMeter * inlineExponentialValues[slot];
            const double specificVolume = 1.0 / density;
            double solidSpecificVolume = 0.0;
            double liquidSpecificVolume = 0.0;
            if (liquidFraction <= 0.0) {
                solidSpecificVolume = specificVolume;
            } else if (liquidFraction >= 1.0) {
                liquidSpecificVolume = specificVolume;
            } else {
                const double solidWeight = 1.0 - liquidFraction;
                const double meltingFactor = hasCachedMeltingFactors ? speciesMeltingExpansionFactors[index]
                                                                     : std::exp(equation.meltingExpansionFraction);
                const double liquidWeight = liquidFraction * meltingFactor;
                solidSpecificVolume = specificVolume * (solidWeight / (solidWeight + liquidWeight));
                liquidSpecificVolume = specificVolume - solidSpecificVolume;
            }
            const double logLiquid =
                hasCachedLogs ? speciesLogLiquidViscosities[index] : std::log(equation.liquidViscosityPascalSeconds);
            const double logSolid = hasCachedLogs ? speciesLogSolidReferenceViscosities[index]
                                                  : std::log(equation.solidReferenceViscosityPascalSeconds);
            accumulateSpeciesMobilityWithBounds(
                accumulator, equation, logLiquid, logSolid, clampedPressure, clampedTemperature, inlineSolidus[slot],
                inlineLiquidus[slot], massKilograms * solidSpecificVolume, massKilograms * liquidSpecificVolume);
        }
        return;
    }

    for (std::size_t index = 0U; index < speciesCount; ++index) {
        const double massKilograms = speciesMassesKilograms[index];
        const auto* equation = speciesEquations[index];
        if (!(massKilograms > 0.0) || equation == nullptr) {
            continue;
        }
        const auto [solidusKelvin, liquidusKelvin] =
            hasPrecomputed
                ? std::pair{precomputedPressures[index].solidusKelvin, precomputedPressures[index].liquidusKelvin}
                : thermodynamics::solidusAndLiquidusTemperaturesKelvin(*equation, clampedPressure);
        const double compressionLogarithm =
            hasPrecomputed ? precomputedPressures[index].compressionLogarithm
                           : thermodynamics::compressionLogarithmAtPressure(*equation, clampedPressure);
        const double liquidFraction =
            thermodynamics::liquidMassFraction(clampedTemperature, solidusKelvin, liquidusKelvin);
        const double thermalExponent = -equation->thermalExpansionCoefficientPerKelvin *
                                           (clampedTemperature - equation->referenceTemperatureKelvin) -
                                       equation->meltingExpansionFraction * liquidFraction;
        const double specificVolume =
            1.0 / (equation->referenceDensityKilogramsPerCubicMeter * std::exp(compressionLogarithm + thermalExponent));
        double solidSpecificVolume = 0.0;
        double liquidSpecificVolume = 0.0;
        if (liquidFraction <= 0.0) {
            solidSpecificVolume = specificVolume;
        } else if (liquidFraction >= 1.0) {
            liquidSpecificVolume = specificVolume;
        } else {
            const double solidWeight = 1.0 - liquidFraction;
            const double meltingFactor = hasCachedMeltingFactors ? speciesMeltingExpansionFactors[index]
                                                                 : std::exp(equation->meltingExpansionFraction);
            const double liquidWeight = liquidFraction * meltingFactor;
            solidSpecificVolume = specificVolume * (solidWeight / (solidWeight + liquidWeight));
            liquidSpecificVolume = specificVolume - solidSpecificVolume;
        }
        const double logLiquid =
            hasCachedLogs ? speciesLogLiquidViscosities[index] : std::log(equation->liquidViscosityPascalSeconds);
        const double logSolid = hasCachedLogs ? speciesLogSolidReferenceViscosities[index]
                                              : std::log(equation->solidReferenceViscosityPascalSeconds);
        accumulateSpeciesMobilityWithBounds(accumulator, *equation, logLiquid, logSolid, clampedPressure,
                                            clampedTemperature, solidusKelvin, liquidusKelvin,
                                            massKilograms * solidSpecificVolume, massKilograms * liquidSpecificVolume);
    }
}

[[nodiscard]] CellMechanicalMobility finalizeMobility(const MobilityAccumulator& accumulator) noexcept {
    const double liquidFraction =
        accumulator.totalVolumeCubicMeters > 0.0
            ? std::clamp(accumulator.liquidVolumeCubicMeters / accumulator.totalVolumeCubicMeters, 0.0, 1.0)
            : 0.0;
    const double percolationThreshold =
        accumulator.viscosityVolumeCubicMeters > 0.0
            ? std::clamp(accumulator.weightedPercolationThreshold / accumulator.viscosityVolumeCubicMeters, 0.0, 1.0)
            : 0.40;
    const double fluidMobility = rheology::computeSmoothFluidMobilityFactor(liquidFraction, percolationThreshold);
    const double tidalYield = solidElasticTidalYieldFactor + (1.0 - solidElasticTidalYieldFactor) * fluidMobility;

    double effectiveViscosity = 0.0;
    if (accumulator.viscosityVolumeCubicMeters > 0.0) {
        const double meanLogViscosity =
            accumulator.weightedLogEffectiveViscosity / accumulator.viscosityVolumeCubicMeters;
        effectiveViscosity = std::min(std::exp(meanLogViscosity), rheology::maximumShearViscosityPascalSeconds);
    }

    return CellMechanicalMobility{
        .liquidVolumeFraction = liquidFraction,
        .effectiveViscosityPascalSeconds = effectiveViscosity,
        .fluidMobilityFactor = fluidMobility,
        .tidalYieldFactor = tidalYield,
    };
}

} // namespace

double computeSmoothFluidMobilityFactor(double liquidVolumeFraction, double percolationThreshold) noexcept {
    return rheology::computeSmoothFluidMobilityFactor(liquidVolumeFraction, percolationThreshold);
}

CellMechanicalMobility evaluateCellMobilityFromSpecies(
    std::span<const double> speciesMassesKilograms,
    std::span<const thermodynamics::MaterialEquationOfState* const> speciesEquations, double pressurePascals,
    double temperatureKelvin, std::span<const PrecomputedSpeciesPressure> precomputedPressures) noexcept {
    MobilityAccumulator accumulator{};
    accumulateSpeciesRangeMobility(accumulator, speciesMassesKilograms, speciesEquations, {}, {}, pressurePascals,
                                   temperatureKelvin, precomputedPressures, {});
    return finalizeMobility(accumulator);
}

double evaluateCellEffectiveViscosityFromSpecies(
    std::span<const double> speciesMassesKilograms,
    std::span<const thermodynamics::MaterialEquationOfState* const> speciesEquations,
    std::span<const double> speciesLogLiquidViscosities, std::span<const double> speciesLogSolidReferenceViscosities,
    double pressurePascals, double temperatureKelvin, std::span<const PrecomputedSpeciesPressure> precomputedPressures,
    std::span<const double> speciesMeltingExpansionFactors) noexcept {
    MobilityAccumulator accumulator{};
    accumulateSpeciesRangeMobility(accumulator, speciesMassesKilograms, speciesEquations, speciesLogLiquidViscosities,
                                   speciesLogSolidReferenceViscosities, pressurePascals, temperatureKelvin,
                                   precomputedPressures, speciesMeltingExpansionFactors);
    if (!(accumulator.viscosityVolumeCubicMeters > 0.0)) {
        return 0.0;
    }
    const double meanLogViscosity = accumulator.weightedLogEffectiveViscosity / accumulator.viscosityVolumeCubicMeters;
    return std::min(std::exp(meanLogViscosity), rheology::maximumShearViscosityPascalSeconds);
}

std::expected<std::vector<CellMechanicalMobility>, std::string> computeCellMobilities(
    std::span<const thermodynamics::ThermodynamicState> states, std::span<const thermodynamics::ComponentLaw> laws,
    core::WorkQueue* workQueue) {
    constexpr std::size_t directEquationCapacity = 32U;
    std::array<const thermodynamics::MaterialEquationOfState*, directEquationCapacity> directEquations{};
    std::array<double, directEquationCapacity> directLogLiquid{};
    std::array<double, directEquationCapacity> directLogSolid{};
    for (const auto& law : laws) {
        if (law.component < directEquationCapacity && directEquations[law.component] == nullptr) {
            directEquations[law.component] = &law.equationOfState;
            directLogLiquid[law.component] = law.equationOfState.liquidViscosityPascalSeconds > 0.0
                                                 ? std::log(law.equationOfState.liquidViscosityPascalSeconds)
                                                 : 0.0;
            directLogSolid[law.component] = law.equationOfState.solidReferenceViscosityPascalSeconds > 0.0
                                                ? std::log(law.equationOfState.solidReferenceViscosityPascalSeconds)
                                                : 0.0;
        }
    }

    const std::size_t cellCount = states.size();
    std::vector<CellMechanicalMobility> mobilities(cellCount);
    std::atomic<std::size_t> firstFailedCell{cellCount};
    std::mutex errorMutex;
    std::optional<std::string> errorMessage;

    const auto evaluateRange = [&](std::size_t beginCell, std::size_t endCell) {
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            MobilityAccumulator accumulator{};
            const auto& state = states[cellIndex];
            const double clampedPressure = std::max(0.0, state.pressurePascals);
            for (const auto& phase : state.components) {
                const thermodynamics::MaterialEquationOfState* equation = nullptr;
                double logLiquid = 0.0;
                double logSolid = 0.0;
                if (phase.component < directEquationCapacity && directEquations[phase.component] != nullptr) {
                    equation = directEquations[phase.component];
                    logLiquid = directLogLiquid[phase.component];
                    logSolid = directLogSolid[phase.component];
                } else {
                    equation = thermodynamics::findMaterialEquationOfState(laws, phase.component);
                    if (equation != nullptr) {
                        logLiquid = equation->liquidViscosityPascalSeconds > 0.0
                                        ? std::log(equation->liquidViscosityPascalSeconds)
                                        : 0.0;
                        logSolid = equation->solidReferenceViscosityPascalSeconds > 0.0
                                       ? std::log(equation->solidReferenceViscosityPascalSeconds)
                                       : 0.0;
                    }
                }
                if (equation == nullptr) {
                    const std::lock_guard lock{errorMutex};
                    if (cellIndex < firstFailedCell.load(std::memory_order_relaxed)) {
                        firstFailedCell.store(cellIndex, std::memory_order_relaxed);
                        errorMessage = std::format("Missing material equation of state for component {} at cell {}",
                                                   phase.component, cellIndex);
                    }
                    return;
                }
                const auto [solidusKelvin, liquidusKelvin] =
                    thermodynamics::solidusAndLiquidusTemperaturesKelvin(*equation, clampedPressure);
                accumulateSpeciesMobilityWithBounds(accumulator, *equation, logLiquid, logSolid, clampedPressure,
                                                    state.temperatureKelvin, solidusKelvin, liquidusKelvin,
                                                    phase.solidVolumeCubicMeters, phase.liquidVolumeCubicMeters);
            }
            mobilities[cellIndex] = finalizeMobility(accumulator);
        }
    };

    constexpr std::size_t mobilityChunkSize = 2048U;
    if (workQueue != nullptr && cellCount >= 2U * mobilityChunkSize) {
        const std::size_t chunkCount = (cellCount + mobilityChunkSize - 1U) / mobilityChunkSize;
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) {
            const std::size_t beginCell = chunkIndex * mobilityChunkSize;
            const std::size_t endCell = std::min(beginCell + mobilityChunkSize, cellCount);
            evaluateRange(beginCell, endCell);
        });
    } else {
        evaluateRange(0U, cellCount);
    }

    if (errorMessage) {
        return std::unexpected(std::move(*errorMessage));
    }
    return mobilities;
}

} // namespace derivean::simulation::radialMechanics
