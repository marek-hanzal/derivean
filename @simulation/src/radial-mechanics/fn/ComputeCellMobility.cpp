#include "radial-mechanics/fn/ComputeCellMobility.hpp"

#include "radial-mechanics/constant/RadialMechanicsConstants.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"

#include <algorithm>
#include <cmath>
#include <format>

namespace derivean::simulation::radialMechanics {
namespace {

[[nodiscard]] CellMechanicalMobility assembleMobility(double totalVolumeCubicMeters, double liquidVolumeCubicMeters,
                                                      double viscosityVolumeCubicMeters, double weightedLogLiquid,
                                                      double weightedLogSolid,
                                                      double weightedPercolationThreshold) noexcept {
    const double liquidFraction =
        totalVolumeCubicMeters > 0.0 ? std::clamp(liquidVolumeCubicMeters / totalVolumeCubicMeters, 0.0, 1.0) : 0.0;
    const double percolationThreshold =
        viscosityVolumeCubicMeters > 0.0
            ? std::clamp(weightedPercolationThreshold / viscosityVolumeCubicMeters, 0.0, 1.0)
            : 0.40;
    const double fluidMobility = computeSmoothFluidMobilityFactor(liquidFraction, percolationThreshold);
    const double tidalYield = solidElasticTidalYieldFactor + (1.0 - solidElasticTidalYieldFactor) * fluidMobility;

    double effectiveViscosity = 0.0;
    if (viscosityVolumeCubicMeters > 0.0) {
        const double meanLogLiquid = weightedLogLiquid / viscosityVolumeCubicMeters;
        const double meanLogSolid = weightedLogSolid / viscosityVolumeCubicMeters;
        const double logViscosity = (1.0 - fluidMobility) * meanLogSolid + fluidMobility * meanLogLiquid;
        effectiveViscosity = std::exp(logViscosity);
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
    const double clampedFraction = std::clamp(liquidVolumeFraction, 0.0, 1.0);
    if (clampedFraction <= 0.0) {
        return 0.0;
    }
    if (clampedFraction >= 1.0) {
        return 1.0;
    }
    const double clampedThreshold = std::clamp(percolationThreshold, 0.0, 1.0);
    const double inverseWidth = 1.0 / defaultRheologicalTransitionWidth;
    const double lowerBound = std::erf(-clampedThreshold * inverseWidth);
    const double upperBound = std::erf((1.0 - clampedThreshold) * inverseWidth);
    const double span = upperBound - lowerBound;
    if (!(span > 0.0)) {
        return clampedFraction;
    }
    const double evaluated = std::erf((clampedFraction - clampedThreshold) * inverseWidth);
    return std::clamp((evaluated - lowerBound) / span, 0.0, 1.0);
}

CellMechanicalMobility evaluateCellMobilityFromSpecies(
    std::span<const double> speciesMassesKilograms,
    std::span<const thermodynamics::MaterialEquationOfState* const> speciesEquations, double pressurePascals,
    double temperatureKelvin) noexcept {
    double totalVolume = 0.0;
    double liquidVolume = 0.0;
    double viscosityVolume = 0.0;
    double weightedLogLiquid = 0.0;
    double weightedLogSolid = 0.0;
    double weightedThreshold = 0.0;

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
        const double solidVolume = massKilograms * phase.solidVolumeCubicMetersPerKilogram;
        const double moltenVolume = massKilograms * phase.liquidVolumeCubicMetersPerKilogram;
        const double speciesVolume = solidVolume + moltenVolume;
        totalVolume += speciesVolume;
        liquidVolume += moltenVolume;

        if (equation->liquidViscosityPascalSeconds > 0.0 && equation->solidReferenceViscosityPascalSeconds > 0.0 &&
            speciesVolume > 0.0) {
            viscosityVolume += speciesVolume;
            weightedLogLiquid += speciesVolume * std::log(equation->liquidViscosityPascalSeconds);
            weightedLogSolid += speciesVolume * std::log(equation->solidReferenceViscosityPascalSeconds);
            weightedThreshold += speciesVolume * equation->meltPercolationThreshold;
        }
    }

    return assembleMobility(totalVolume, liquidVolume, viscosityVolume, weightedLogLiquid, weightedLogSolid,
                            weightedThreshold);
}

std::expected<std::vector<CellMechanicalMobility>, std::string> computeCellMobilities(
    std::span<const thermodynamics::ThermodynamicState> states, std::span<const thermodynamics::ComponentLaw> laws) {
    std::vector<CellMechanicalMobility> mobilities;
    mobilities.reserve(states.size());

    for (std::size_t cellIndex = 0U; cellIndex < states.size(); ++cellIndex) {
        double totalVolume = 0.0;
        double liquidVolume = 0.0;
        double viscosityVolume = 0.0;
        double weightedLogLiquid = 0.0;
        double weightedLogSolid = 0.0;
        double weightedThreshold = 0.0;

        for (const auto& phase : states[cellIndex].components) {
            const auto* equation = thermodynamics::findMaterialEquationOfState(laws, phase.component);
            if (equation == nullptr) {
                return std::unexpected(std::format("Missing material equation of state for component {} at cell {}",
                                                   phase.component, cellIndex));
            }
            const double speciesVolume = phase.solidVolumeCubicMeters + phase.liquidVolumeCubicMeters;
            totalVolume += speciesVolume;
            liquidVolume += phase.liquidVolumeCubicMeters;
            if (equation->liquidViscosityPascalSeconds > 0.0 && equation->solidReferenceViscosityPascalSeconds > 0.0 &&
                speciesVolume > 0.0) {
                viscosityVolume += speciesVolume;
                weightedLogLiquid += speciesVolume * std::log(equation->liquidViscosityPascalSeconds);
                weightedLogSolid += speciesVolume * std::log(equation->solidReferenceViscosityPascalSeconds);
                weightedThreshold += speciesVolume * equation->meltPercolationThreshold;
            }
        }

        mobilities.push_back(assembleMobility(totalVolume, liquidVolume, viscosityVolume, weightedLogLiquid,
                                              weightedLogSolid, weightedThreshold));
    }
    return mobilities;
}

} // namespace derivean::simulation::radialMechanics
