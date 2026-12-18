// Cohesive cell phase-mobility and effective-viscosity evaluator (319 lines): computes volume-weighted
// log-space shear viscosity and melt percolation mobility from Gibbs-derived EOS volumes (docs/credits.md).
#include "radial-mechanics/fn/ComputeCellMobility.hpp"

#include "radial-mechanics/constant/RadialMechanicsConstants.hpp"
#include "rheology/constant/RheologyConstants.hpp"
#include "rheology/fn/ShearViscosity.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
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

struct MobilityAccumulator {
    double totalVolumeCubicMeters = 0.0;
    double solidVolumeCubicMeters = 0.0;
    double liquidVolumeCubicMeters = 0.0;
    double liquidViscosityVolumeCubicMeters = 0.0;
    double weightedLogSolidViscosity = 0.0;
    double weightedLogLiquidViscosity = 0.0;
    double percolationVolumeCubicMeters = 0.0;
    double weightedPercolationThreshold = 0.0;
};

void accumulateSpeciesMobilityWithBounds(MobilityAccumulator& accumulator,
                                         const thermodynamics::MaterialEquationOfState& equation,
                                         double logLiquidReferenceViscosity, double logSolidReferenceViscosity,
                                         double clampedPressure, double temperatureKelvin, double solidusKelvin,
                                         double liquidusKelvin, double solidVolumeCubicMeters,
                                         double liquidVolumeCubicMeters) noexcept {
    const double safeSolidVolume = std::max(solidVolumeCubicMeters, 0.0);
    const double safeLiquidVolume = std::max(liquidVolumeCubicMeters, 0.0);
    const double speciesVolume = safeSolidVolume + safeLiquidVolume;
    accumulator.totalVolumeCubicMeters += speciesVolume;
    accumulator.liquidVolumeCubicMeters += safeLiquidVolume;

    if (!(equation.liquidViscosityPascalSeconds > 0.0) || !(equation.solidReferenceViscosityPascalSeconds > 0.0) ||
        !(speciesVolume > 0.0)) {
        return;
    }

    accumulator.percolationVolumeCubicMeters += speciesVolume;
    accumulator.weightedPercolationThreshold += speciesVolume * equation.meltPercolationThreshold;

    // Unified two-phase suspension rheology matching mantle-convection/fn/EvaluateConvectionBuoyancy.cpp:
    // include the 660 km high-pressure phase-transition creep jump and pool pure solid-framework vs pure liquid
    // log-viscosities separately, then apply ONE Costa et al. (2009) transition across the cell's total melt fraction.
    rheology::ShearViscosityInputs phaseInputs{
        .temperatureKelvin = temperatureKelvin,
        .solidusTemperatureKelvin = solidusKelvin,
        .liquidusTemperatureKelvin = liquidusKelvin,
        .liquidFraction = 0.0,
        .liquidViscosityPascalSeconds = equation.liquidViscosityPascalSeconds,
        .solidReferenceViscosityPascalSeconds = equation.solidReferenceViscosityPascalSeconds,
        .meltPercolationThreshold = equation.meltPercolationThreshold,
        .pressurePascals = clampedPressure,
        .solidActivationEnergyJoulesPerMole = equation.solidActivationEnergyJoulesPerMole,
        .activationVolumeCubicMetersPerMole = equation.activationVolumeCubicMetersPerMole,
        .solidReferenceTemperatureKelvin = equation.solidReferenceTemperatureKelvin,
        .solidReferencePressurePascals = equation.solidReferencePressurePascals,
        .highPressureCreepTransitionPressurePascals = equation.highPressureCreepTransitionPressurePascals,
        .highPressureCreepTransitionWidthPascals = equation.highPressureCreepTransitionWidthPascals,
        .highPressureCreepViscosityMultiplier = equation.highPressureCreepViscosityMultiplier,
    };

    if (safeSolidVolume > 0.0) {
        phaseInputs.liquidFraction = 0.0;
        const double logSolidViscosity = rheology::computeLogEffectiveShearViscosityWithCachedLogs(
            phaseInputs, logLiquidReferenceViscosity, logSolidReferenceViscosity);
        if (std::isfinite(logSolidViscosity)) {
            accumulator.solidVolumeCubicMeters += safeSolidVolume;
            accumulator.weightedLogSolidViscosity += safeSolidVolume * logSolidViscosity;
        }
    }
    if (safeLiquidVolume > 0.0) {
        phaseInputs.liquidFraction = 1.0;
        const double logLiquidViscosity = rheology::computeLogEffectiveShearViscosityWithCachedLogs(
            phaseInputs, logLiquidReferenceViscosity, logSolidReferenceViscosity);
        if (std::isfinite(logLiquidViscosity)) {
            accumulator.liquidViscosityVolumeCubicMeters += safeLiquidVolume;
            accumulator.weightedLogLiquidViscosity += safeLiquidVolume * logLiquidViscosity;
        }
    }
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

    for (std::size_t index = 0U; index < speciesCount; ++index) {
        const double massKilograms = speciesMassesKilograms[index];
        const auto* equation = speciesEquations[index];
        if (!(massKilograms > 0.0) || equation == nullptr) {
            continue;
        }
        double solidusKelvin = 0.0;
        double liquidusKelvin = 0.0;
        double coldCompressionFactor = 1.0;
        if (hasPrecomputed) {
            solidusKelvin = precomputedPressures[index].solidusKelvin;
            liquidusKelvin = precomputedPressures[index].liquidusKelvin;
            coldCompressionFactor = precomputedPressures[index].coldCompressionFactor;
        } else {
            const auto bounds = thermodynamics::solidusAndLiquidusTemperaturesKelvin(*equation, clampedPressure);
            solidusKelvin = bounds.first;
            liquidusKelvin = bounds.second;
            coldCompressionFactor =
                std::exp(-thermodynamics::compressionLogarithmAtPressure(*equation, clampedPressure));
        }
        const double liquidFraction =
            thermodynamics::liquidMassFraction(clampedTemperature, solidusKelvin, liquidusKelvin);
        const double density = thermodynamics::densityFromPrecomputedFactorsKilogramsPerCubicMeter(
            *equation, coldCompressionFactor, clampedTemperature, liquidFraction);
        const double specificVolume = 1.0 / density;
        double solidSpecificVolume = 0.0;
        double liquidSpecificVolume = 0.0;
        if (liquidFraction <= 0.0) {
            solidSpecificVolume = specificVolume;
        } else if (liquidFraction >= 1.0) {
            liquidSpecificVolume = specificVolume;
        } else {
            const double solidWeight = 1.0 - liquidFraction;
            const double meltingFactor =
                equation->meltingExpansionFraction < 0.0
                    ? std::exp(thermodynamics::effectiveMeltingExpansionAtCompression(*equation, coldCompressionFactor))
                    : (hasCachedMeltingFactors ? speciesMeltingExpansionFactors[index]
                                               : std::exp(equation->meltingExpansionFraction));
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

[[nodiscard]] double evaluatePooledEffectiveViscosityPascalSeconds(const MobilityAccumulator& accumulator,
                                                                   double fluidMobility) noexcept {
    if (accumulator.solidVolumeCubicMeters > 0.0 && accumulator.liquidViscosityVolumeCubicMeters > 0.0) {
        const double logLiquid = accumulator.weightedLogLiquidViscosity / accumulator.liquidViscosityVolumeCubicMeters;
        const double logSolid =
            std::max(logLiquid, accumulator.weightedLogSolidViscosity / accumulator.solidVolumeCubicMeters);
        const double logEffective = (1.0 - fluidMobility) * logSolid + fluidMobility * logLiquid;
        return std::min(std::exp(logEffective), rheology::maximumShearViscosityPascalSeconds);
    }
    if (accumulator.solidVolumeCubicMeters > 0.0) {
        return std::min(std::exp(accumulator.weightedLogSolidViscosity / accumulator.solidVolumeCubicMeters),
                        rheology::maximumShearViscosityPascalSeconds);
    }
    if (accumulator.liquidViscosityVolumeCubicMeters > 0.0) {
        return std::min(std::exp(accumulator.weightedLogLiquidViscosity / accumulator.liquidViscosityVolumeCubicMeters),
                        rheology::maximumShearViscosityPascalSeconds);
    }
    return 0.0;
}

[[nodiscard]] CellMechanicalMobility finalizeMobility(const MobilityAccumulator& accumulator) noexcept {
    const double liquidFraction =
        accumulator.totalVolumeCubicMeters > 0.0
            ? std::clamp(accumulator.liquidVolumeCubicMeters / accumulator.totalVolumeCubicMeters, 0.0, 1.0)
            : 0.0;
    const double percolationThreshold =
        accumulator.percolationVolumeCubicMeters > 0.0
            ? std::clamp(accumulator.weightedPercolationThreshold / accumulator.percolationVolumeCubicMeters, 0.0, 1.0)
            : 0.40;
    const double fluidMobility = rheology::computeSmoothFluidMobilityFactor(liquidFraction, percolationThreshold);
    const double tidalYield = solidElasticTidalYieldFactor + (1.0 - solidElasticTidalYieldFactor) * fluidMobility;
    const double effectiveViscosity = evaluatePooledEffectiveViscosityPascalSeconds(accumulator, fluidMobility);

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
    return finalizeMobility(accumulator).effectiveViscosityPascalSeconds;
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
