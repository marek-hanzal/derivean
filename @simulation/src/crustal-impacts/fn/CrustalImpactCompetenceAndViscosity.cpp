#include "crustal-impacts/fn/BolideImpactPhysics.hpp"

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "rheology/constant/RheologyConstants.hpp"
#include "rheology/fn/ShearViscosity.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::crustalImpacts {
namespace {

[[nodiscard]] double evaluateEquationRelaxationViscosityPascalSeconds(
    const thermodynamics::MaterialEquationOfState& equation, double pressurePascals, double temperatureKelvin,
    double solidusTemperatureKelvin, double liquidusTemperatureKelvin, double surfaceFluidMobilityFactor) noexcept {
    const double clampedPressure = std::max(pressurePascals, 0.0);
    const double safeTemperature = std::max(temperatureKelvin, rheology::minimumArrheniusTemperatureKelvin);
    const auto [equationSolidus, equationLiquidus] =
        thermodynamics::solidusAndLiquidusTemperaturesKelvin(equation, clampedPressure);
    // Use the pressure-consistent Simon-Glatzel equation solidus/liquidus at flow depth (falling back to caller
    // surface solidus/liquidus only when degenerate) so hydrostatic depth stiffening is not discarded.
    const double effectiveSolidus = equationLiquidus > equationSolidus ? equationSolidus : solidusTemperatureKelvin;
    const double effectiveLiquidus = equationLiquidus > equationSolidus ? equationLiquidus : liquidusTemperatureKelvin;
    const double equationLiquidFraction = std::clamp(
        (safeTemperature - effectiveSolidus) / std::max(effectiveLiquidus - effectiveSolidus, 50.0), 0.0, 1.0);
    // Map surfaceFluidMobilityFactor (0.5 at crystal percolation threshold 0.40) continuously into equivalent
    // liquid fraction so Costa et al. (2009) erf softening in ShearViscosity.cpp matches surface mush mobility.
    const double mobilityEquivalentLiquidFraction = std::clamp(
        2.0 * equation.meltPercolationThreshold * std::clamp(surfaceFluidMobilityFactor, 0.0, 1.0), 0.0, 1.0);
    const double effectiveLiquidFraction = std::max(equationLiquidFraction, mobilityEquivalentLiquidFraction);
    return rheology::computeEffectiveShearViscosityFromEquationOfState(equation, clampedPressure, safeTemperature,
                                                                       effectiveLiquidFraction);
}

} // namespace

double computeSolidCrustCompetenceFactor(double surfaceSkinTemperatureKelvin, double structuralSolidusTemperatureKelvin,
                                         double structuralLiquidusTemperatureKelvin,
                                         double surfaceFluidMobilityFactor) noexcept {
    const double safeSolidus = std::max(structuralSolidusTemperatureKelvin, 500.0);
    const double safeLiquidus = std::max(structuralLiquidusTemperatureKelvin, safeSolidus + 100.0);
    const double thermalCompetence =
        1.0 - evaluateCubicSmoothstep(safeSolidus, safeLiquidus, surfaceSkinTemperatureKelvin);
    const double mobilityCompetence =
        1.0 - evaluateCubicSmoothstep(solidCrustMobilityCompetenceStart, solidCrustMobilityCompetenceEnd,
                                      std::clamp(surfaceFluidMobilityFactor, 0.0, 1.0));
    return std::clamp(thermalCompetence * mobilityCompetence, 0.0, 1.0);
}

double computeCrustalRelaxationViscosityPascalSeconds(double felsicMassFraction, double ironMassFraction,
                                                      double pressurePascals, double temperatureKelvin,
                                                      double solidusTemperatureKelvin, double liquidusTemperatureKelvin,
                                                      double surfaceFluidMobilityFactor) noexcept {
    const double clampedFelsic = std::clamp(felsicMassFraction, 0.0, 1.0);
    const double clampedIron = std::clamp(ironMassFraction, 0.0, 1.0 - clampedFelsic);
    const double clampedBasalt = std::max(0.0, 1.0 - clampedFelsic - clampedIron);
    double weightedLogViscositySum = 0.0;
    double totalWeight = 0.0;
    const auto accumulateConstituent = [&](const thermodynamics::MaterialEquationOfState& equation,
                                           double weight) noexcept {
        if (!(weight > 1.0e-6)) {
            return;
        }
        const double constituentViscosity = evaluateEquationRelaxationViscosityPascalSeconds(
            equation, pressurePascals, temperatureKelvin, solidusTemperatureKelvin, liquidusTemperatureKelvin,
            surfaceFluidMobilityFactor);
        weightedLogViscositySum += weight * std::log(std::max(constituentViscosity, 1.0e-3));
        totalWeight += weight;
    };

    accumulateConstituent(thermodynamics::felsicEquationOfState, clampedFelsic);
    accumulateConstituent(thermodynamics::basaltEquationOfState, clampedBasalt);
    accumulateConstituent(thermodynamics::ironEquationOfState, clampedIron);
    if (!(totalWeight > 0.0)) {
        return evaluateEquationRelaxationViscosityPascalSeconds(thermodynamics::basaltEquationOfState, pressurePascals,
                                                                temperatureKelvin, solidusTemperatureKelvin,
                                                                liquidusTemperatureKelvin, surfaceFluidMobilityFactor);
    }
    const double blended = std::exp(weightedLogViscositySum / totalWeight);
    return std::isfinite(blended) ? std::min(blended, rheology::maximumShearViscosityPascalSeconds)
                                  : rheology::maximumShearViscosityPascalSeconds;
}

} // namespace derivean::simulation::crustalImpacts
