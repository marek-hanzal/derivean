#include "radial-mechanics/fn/ComputeCellMobility.hpp"

#include "radial-mechanics/constant/RadialMechanicsConstants.hpp"
#include "rheology/constant/RheologyConstants.hpp"
#include "rheology/fn/ShearViscosity.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"

#include <algorithm>
#include <cmath>
#include <format>

namespace derivean::simulation::radialMechanics {
namespace {

struct MobilityAccumulator {
    double totalVolumeCubicMeters = 0.0;
    double liquidVolumeCubicMeters = 0.0;
    double viscosityVolumeCubicMeters = 0.0;
    double weightedLogLiquid = 0.0;
    double weightedLogSolid = 0.0;
    double weightedPercolationThreshold = 0.0;
    double weightedSolidHomologousPressure = 0.0;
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
    const double referenceSolidus = std::max(equation.solidus.referenceTemperatureKelvin, 1.0);
    const double solidusKelvin = thermodynamics::solidusTemperatureKelvin(equation, clampedPressure);
    const double liquidusKelvin = thermodynamics::liquidusTemperatureKelvin(equation, clampedPressure);
    const double homologousPressureRatio = std::max(0.0, (solidusKelvin / referenceSolidus) - 1.0);

    const double liquidViscosity = rheology::computeArrheniusScaledViscosityPascalSeconds(
        equation.liquidViscosityPascalSeconds, temperatureKelvin, liquidusKelvin,
        rheology::defaultLiquidArrheniusActivationRatio, rheology::minimumLiquidArrheniusExponent,
        rheology::maximumLiquidArrheniusExponent);
    const double solidViscosity = std::max(
        liquidViscosity, rheology::computeArrheniusScaledViscosityPascalSeconds(
                             equation.solidReferenceViscosityPascalSeconds, temperatureKelvin, solidusKelvin,
                             rheology::defaultSolidArrheniusActivationRatio, rheology::minimumSolidArrheniusExponent,
                             rheology::maximumSolidArrheniusExponent));

    accumulator.viscosityVolumeCubicMeters += speciesVolume;
    accumulator.weightedLogLiquid += speciesVolume * std::log(liquidViscosity);
    accumulator.weightedLogSolid += speciesVolume * std::log(solidViscosity);
    accumulator.weightedPercolationThreshold += speciesVolume * equation.meltPercolationThreshold;
    accumulator.weightedSolidHomologousPressure += solidVolumeCubicMeters * homologousPressureRatio;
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
        const double meanLogLiquid = accumulator.weightedLogLiquid / accumulator.viscosityVolumeCubicMeters;
        const double meanLogSolid = accumulator.weightedLogSolid / accumulator.viscosityVolumeCubicMeters;
        const double meanSolidHomologousPressure =
            accumulator.weightedSolidHomologousPressure / accumulator.viscosityVolumeCubicMeters;
        // Smooth C^infinity lower-mantle crystal-mush pressure drag (Karato & Wu 1993; Liebske et al. 2005;
        // Rubie et al. 2007; Kleine et al. 2002): strictly 0 at P = 0 and in pure crystal-free liquid
        // (solidVolume == 0), smoothly saturating to diapir/percolation drag (~1e7 Pa*s) in the partially
        // crystalline deep lower mantle so core formation progresses over ~5-15 Myr without lateral cliffs.
        constexpr double maximumLowerMantleMushLogDrag = 15.8;
        constexpr double lowerMantleMushPressureScale = 0.30;
        const double logMushPressureDrag =
            maximumLowerMantleMushLogDrag * std::tanh(meanSolidHomologousPressure / lowerMantleMushPressureScale);
        const double effectiveLogLiquid = std::min(meanLogLiquid + logMushPressureDrag, meanLogSolid);
        const double logViscosity = (1.0 - fluidMobility) * meanLogSolid + fluidMobility * effectiveLogLiquid;
        effectiveViscosity = std::min(std::exp(logViscosity), rheology::maximumShearViscosityPascalSeconds);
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
    std::span<const thermodynamics::ThermodynamicState> states, std::span<const thermodynamics::ComponentLaw> laws) {
    std::vector<CellMechanicalMobility> mobilities;
    mobilities.reserve(states.size());

    for (std::size_t cellIndex = 0U; cellIndex < states.size(); ++cellIndex) {
        MobilityAccumulator accumulator{};
        const auto& state = states[cellIndex];
        for (const auto& phase : state.components) {
            const auto* equation = thermodynamics::findMaterialEquationOfState(laws, phase.component);
            if (equation == nullptr) {
                return std::unexpected(std::format("Missing material equation of state for component {} at cell {}",
                                                   phase.component, cellIndex));
            }
            accumulateSpeciesMobility(accumulator, *equation, state.pressurePascals, state.temperatureKelvin,
                                      phase.solidVolumeCubicMeters, phase.liquidVolumeCubicMeters);
        }
        mobilities.push_back(finalizeMobility(accumulator));
    }
    return mobilities;
}

} // namespace derivean::simulation::radialMechanics
