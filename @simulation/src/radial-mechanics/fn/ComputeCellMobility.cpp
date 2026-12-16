#include "radial-mechanics/fn/ComputeCellMobility.hpp"

#include "radial-mechanics/constant/RadialMechanicsConstants.hpp"
#include "rheology/constant/RheologyConstants.hpp"
#include "rheology/fn/ShearViscosity.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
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

void accumulateSpeciesMobility(MobilityAccumulator& accumulator,
                               const thermodynamics::MaterialEquationOfState& equation, double pressurePascals,
                               double temperatureKelvin, double solidVolumeCubicMeters,
                               double liquidVolumeCubicMeters) noexcept {
    const double speciesVolume = solidVolumeCubicMeters + liquidVolumeCubicMeters;
    accumulator.totalVolumeCubicMeters += speciesVolume;
    accumulator.liquidVolumeCubicMeters += liquidVolumeCubicMeters;

    if (!(equation.liquidViscosityPascalSeconds > 0.0) || !(equation.solidReferenceViscosityPascalSeconds > 0.0) ||
        !(speciesVolume > 0.0)) {
        return;
    }

    const double clampedPressure = std::max(0.0, pressurePascals);
    const double speciesLiquidFraction = std::clamp(liquidVolumeCubicMeters / speciesVolume, 0.0, 1.0);
    // Data-driven Karato & Wu (1993) pressure-temperature solid creep + Costa et al. (2009) phase transition
    // evaluated per species so each phase retains its true crystalline or liquid viscosity without curve-fitted drag.
    const double speciesViscosity = rheology::computeEffectiveShearViscosityFromEquationOfState(
        equation, clampedPressure, temperatureKelvin, speciesLiquidFraction);
    if (!(speciesViscosity > 0.0)) {
        return;
    }

    accumulator.viscosityVolumeCubicMeters += speciesVolume;
    accumulator.weightedLogEffectiveViscosity += speciesVolume * std::log(speciesViscosity);
    accumulator.weightedPercolationThreshold += speciesVolume * equation.meltPercolationThreshold;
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
    double temperatureKelvin) noexcept {
    MobilityAccumulator accumulator{};
    const double clampedPressure = std::max(0.0, pressurePascals);
    const double clampedTemperature = std::max(0.0, temperatureKelvin);

    for (std::size_t index = 0U; index < speciesMassesKilograms.size(); ++index) {
        const double massKilograms = speciesMassesKilograms[index];
        if (!(massKilograms > 0.0)) {
            continue;
        }
        const auto* equation = speciesEquations[index];
        if (equation == nullptr) {
            continue;
        }
        const auto phase = thermodynamics::evaluateMaterialProperties(*equation, clampedPressure, clampedTemperature);
        accumulateSpeciesMobility(accumulator, *equation, clampedPressure, clampedTemperature,
                                  massKilograms * phase.solidVolumeCubicMetersPerKilogram,
                                  massKilograms * phase.liquidVolumeCubicMetersPerKilogram);
    }
    return finalizeMobility(accumulator);
}

std::expected<std::vector<CellMechanicalMobility>, std::string> computeCellMobilities(
    std::span<const thermodynamics::ThermodynamicState> states, std::span<const thermodynamics::ComponentLaw> laws,
    core::WorkQueue* workQueue) {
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
                const auto* equation = thermodynamics::findMaterialEquationOfState(laws, phase.component);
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
