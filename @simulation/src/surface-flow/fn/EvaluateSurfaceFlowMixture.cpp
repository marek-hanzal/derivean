#include "surface-flow/fn/EvaluateSurfaceFlowMixture.hpp"

#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <limits>

namespace derivean::simulation::surfaceFlow {

std::expected<SurfaceFlowMixtureProperties, std::string> evaluateSurfaceFlowMixture(
    const thermodynamics::ThermodynamicState& state, std::span<const thermodynamics::ComponentLaw> laws) {
    const double pressurePascals = std::max(0.0, state.pressurePascals);
    double totalMass = 0.0;
    double totalVolume = 0.0;
    double liquidMass = 0.0;
    double liquidVolume = 0.0;
    double weightedDensity = 0.0;
    double weightedHeatCapacity = 0.0;
    double weightedLatentHeat = 0.0;
    double minimumSolidus = std::numeric_limits<double>::max();
    double weightedSolidus = 0.0;
    double weightedLiquidus = 0.0;
    double weightedConductivity = 0.0;
    double weightedEmissivity = 0.0;
    double weightedAlbedo = 0.0;
    double viscosityVolume = 0.0;
    double weightedLogLiquidViscosity = 0.0;
    double weightedLogSolidViscosity = 0.0;
    double weightedPercolation = 0.0;

    for (const auto& phase : state.components) {
        const auto* equation = thermodynamics::findMaterialEquationOfState(laws, phase.component);
        if (equation == nullptr) {
            return std::unexpected(std::format("Missing equation of state for component {}", phase.component));
        }
        const double speciesMass = phase.solidMassKilograms + phase.liquidMassKilograms;
        const double speciesVolume = phase.solidVolumeCubicMeters + phase.liquidVolumeCubicMeters;
        totalMass += speciesMass;
        totalVolume += speciesVolume;
        liquidMass += phase.liquidMassKilograms;
        liquidVolume += phase.liquidVolumeCubicMeters;

        const double speciesSolidus = thermodynamics::solidusTemperatureKelvin(*equation, pressurePascals);
        const double speciesLiquidus = thermodynamics::liquidusTemperatureKelvin(*equation, pressurePascals);
        weightedDensity += speciesVolume * equation->referenceDensityKilogramsPerCubicMeter;
        weightedHeatCapacity += speciesMass * equation->specificHeatCapacityJoulesPerKilogramKelvin;
        weightedLatentHeat += speciesMass * equation->latentHeatOfFusionJoulesPerKilogram;
        if (speciesMass > 0.0) {
            // First-melt onset solidus of a multi-component mechanical mixture is the lowest-melting phase solidus.
            minimumSolidus = std::min(minimumSolidus, speciesSolidus);
            weightedSolidus += speciesMass * speciesSolidus;
            weightedLiquidus += speciesMass * speciesLiquidus;
        }
        weightedConductivity += speciesVolume * equation->thermalConductivityWattsPerMeterKelvin;
        weightedEmissivity += speciesVolume * equation->surfaceThermalEmissivity;
        weightedAlbedo += speciesVolume * equation->surfaceBondAlbedo;
        if (equation->liquidViscosityPascalSeconds > 0.0 && equation->solidReferenceViscosityPascalSeconds > 0.0 &&
            speciesVolume > 0.0) {
            viscosityVolume += speciesVolume;
            weightedLogLiquidViscosity += speciesVolume * std::log(equation->liquidViscosityPascalSeconds);
            weightedLogSolidViscosity += speciesVolume * std::log(equation->solidReferenceViscosityPascalSeconds);
            weightedPercolation += speciesVolume * equation->meltPercolationThreshold;
        }
    }

    SurfaceFlowMixtureProperties properties{};
    properties.totalMassKilograms = totalMass;
    properties.totalVolumeCubicMeters = totalVolume;
    properties.liquidMassKilograms = liquidMass;
    properties.liquidVolumeCubicMeters = liquidVolume;
    if (totalMass > 0.0) {
        properties.specificHeatCapacityJoulesPerKilogramKelvin = weightedHeatCapacity / totalMass;
        properties.latentHeatOfFusionJoulesPerKilogram = weightedLatentHeat / totalMass;
        properties.firstMeltSolidusTemperatureKelvin =
            minimumSolidus < std::numeric_limits<double>::max() ? minimumSolidus : 1400.0;
        properties.massWeightedSolidusTemperatureKelvin = weightedSolidus / totalMass;
        properties.liquidusTemperatureKelvin =
            std::max(weightedLiquidus / totalMass, properties.firstMeltSolidusTemperatureKelvin + 50.0);
    }
    if (totalVolume > 0.0) {
        properties.densityKilogramsPerCubicMeter =
            (std::isfinite(state.densityKilogramsPerCubicMeter) && state.densityKilogramsPerCubicMeter > 0.0)
                ? state.densityKilogramsPerCubicMeter
                : (weightedDensity / totalVolume);
        properties.thermalConductivityWattsPerMeterKelvin = weightedConductivity / totalVolume;
        properties.surfaceEmissivity = weightedEmissivity / totalVolume;
        properties.surfaceAlbedo = weightedAlbedo / totalVolume;
    }
    if (viscosityVolume > 0.0) {
        properties.liquidViscosityPascalSeconds = std::exp(weightedLogLiquidViscosity / viscosityVolume);
        properties.solidReferenceViscosityPascalSeconds = std::exp(weightedLogSolidViscosity / viscosityVolume);
        properties.meltPercolationThreshold = weightedPercolation / viscosityVolume;
    }
    return properties;
}

} // namespace derivean::simulation::surfaceFlow
