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

namespace derivean::simulation::radialMechanics {
namespace {

struct MobilityAccumulator {
    double totalVolumeCubicMeters = 0.0;
    double liquidVolumeCubicMeters = 0.0;
    double viscosityVolumeCubicMeters = 0.0;
    double weightedLogEffectiveViscosity = 0.0;
    double weightedPercolationThreshold = 0.0;
};

void accumulateSpeciesMobilityWithBounds(MobilityAccumulator& accumulator,
                                         const thermodynamics::MaterialEquationOfState& equation,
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
    // evaluated per species so each phase retains its true crystalline or liquid viscosity without curve-fitted drag.
    const double speciesViscosity =
        rheology::computeEffectiveShearViscosityPascalSeconds(rheology::ShearViscosityInputs{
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
        });
    if (!(speciesViscosity > 0.0)) {
        return;
    }

    accumulator.viscosityVolumeCubicMeters += speciesVolume;
    accumulator.weightedLogEffectiveViscosity += speciesVolume * std::log(speciesViscosity);
    accumulator.weightedPercolationThreshold += speciesVolume * equation.meltPercolationThreshold;
}

void accumulateSpeciesMobility(MobilityAccumulator& accumulator,
                               const thermodynamics::MaterialEquationOfState& equation, double pressurePascals,
                               double temperatureKelvin, double solidVolumeCubicMeters,
                               double liquidVolumeCubicMeters) noexcept {
    const double clampedPressure = std::max(0.0, pressurePascals);
    const auto [solidusKelvin, liquidusKelvin] =
        thermodynamics::solidusAndLiquidusTemperaturesKelvin(equation, clampedPressure);
    accumulateSpeciesMobilityWithBounds(accumulator, equation, clampedPressure, temperatureKelvin, solidusKelvin,
                                        liquidusKelvin, solidVolumeCubicMeters, liquidVolumeCubicMeters);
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
    const double clampedPressure = std::max(0.0, pressurePascals);
    const double clampedTemperature = std::max(0.0, temperatureKelvin);
    const bool hasPrecomputed = precomputedPressures.size() == speciesMassesKilograms.size();

    for (std::size_t index = 0U; index < speciesMassesKilograms.size(); ++index) {
        const double massKilograms = speciesMassesKilograms[index];
        if (!(massKilograms > 0.0)) {
            continue;
        }
        const auto* equation = speciesEquations[index];
        if (equation == nullptr) {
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
        const double density =
            equation->referenceDensityKilogramsPerCubicMeter * std::exp(compressionLogarithm + thermalExponent);
        const double specificVolume = 1.0 / density;
        double solidSpecificVolume = 0.0;
        double liquidSpecificVolume = 0.0;
        if (liquidFraction <= 0.0) {
            solidSpecificVolume = specificVolume;
        } else if (liquidFraction >= 1.0) {
            liquidSpecificVolume = specificVolume;
        } else {
            const double solidWeight = 1.0 - liquidFraction;
            const double liquidWeight = liquidFraction * std::exp(equation->meltingExpansionFraction);
            solidSpecificVolume = specificVolume * (solidWeight / (solidWeight + liquidWeight));
            liquidSpecificVolume = specificVolume - solidSpecificVolume;
        }
        accumulateSpeciesMobilityWithBounds(accumulator, *equation, clampedPressure, clampedTemperature, solidusKelvin,
                                            liquidusKelvin, massKilograms * solidSpecificVolume,
                                            massKilograms * liquidSpecificVolume);
    }
    return finalizeMobility(accumulator);
}

std::expected<std::vector<CellMechanicalMobility>, std::string> computeCellMobilities(
    std::span<const thermodynamics::ThermodynamicState> states, std::span<const thermodynamics::ComponentLaw> laws,
    core::WorkQueue* workQueue) {
    constexpr std::size_t directEquationCapacity = 32U;
    std::array<const thermodynamics::MaterialEquationOfState*, directEquationCapacity> directEquations{};
    for (const auto& law : laws) {
        if (law.component < directEquationCapacity && directEquations[law.component] == nullptr) {
            directEquations[law.component] = &law.equationOfState;
        }
    }
    const auto findEquation =
        [&](std::uint32_t componentKey) noexcept -> const thermodynamics::MaterialEquationOfState* {
        if (componentKey < directEquationCapacity) {
            return directEquations[componentKey];
        }
        return thermodynamics::findMaterialEquationOfState(laws, componentKey);
    };

    const std::size_t cellCount = states.size();
    std::vector<CellMechanicalMobility> mobilities(cellCount);
    std::atomic<std::size_t> firstFailedCell{cellCount};
    std::mutex errorMutex;
    std::optional<std::string> errorMessage;

    const auto evaluateRange = [&](std::size_t beginCell, std::size_t endCell) {
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            MobilityAccumulator accumulator{};
            const auto& state = states[cellIndex];
            for (const auto& phase : state.components) {
                const auto* equation = findEquation(phase.component);
                if (equation == nullptr) {
                    const std::lock_guard lock{errorMutex};
                    if (cellIndex < firstFailedCell.load(std::memory_order_relaxed)) {
                        firstFailedCell.store(cellIndex, std::memory_order_relaxed);
                        errorMessage = std::format("Missing material equation of state for component {} at cell {}",
                                                   phase.component, cellIndex);
                    }
                    return;
                }
                accumulateSpeciesMobility(accumulator, *equation, state.pressurePascals, state.temperatureKelvin,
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
