#include "secular-thermal/fn/SolveImplicitSurfaceSkin.hpp"

#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "secular-thermal/fn/SolveSurfaceSkinNewtonKernel.hpp"

#include <cmath>

namespace derivean::simulation::secularThermal {

ImplicitSurfaceSkinSolution solveImplicitSurfaceSkinTemperatureKelvin(
    double previousSurfaceTemperatureKelvin, double mantlePotentialTemperatureKelvin, double mantleMeltFraction,
    double absorbedSolarFluxWattsPerSquareMeter, double maximumAllowableGeothermalFluxWattsPerSquareMeter,
    double stepDeltaSeconds) noexcept {
    if (!std::isfinite(mantlePotentialTemperatureKelvin) || !std::isfinite(mantleMeltFraction) ||
        !std::isfinite(maximumAllowableGeothermalFluxWattsPerSquareMeter) ||
        maximumAllowableGeothermalFluxWattsPerSquareMeter < 0.0) {
        return ImplicitSurfaceSkinSolution{};
    }

    const auto exchangeParameters =
        buildMantleSurfaceExchangeParameters(mantlePotentialTemperatureKelvin, mantleMeltFraction);
    return solveMonotoneSurfaceSkinNewton(
        previousSurfaceTemperatureKelvin, exchangeParameters, absorbedSolarFluxWattsPerSquareMeter,
        mantlePotentialTemperatureKelvin, stepDeltaSeconds,
        [&](double candidateTemperatureKelvin, double& negativeFluxDerivativeOut) noexcept {
            return evaluateMantleGeothermalHeatFlux(exchangeParameters, candidateTemperatureKelvin,
                                                    maximumAllowableGeothermalFluxWattsPerSquareMeter,
                                                    &negativeFluxDerivativeOut);
        });
}

} // namespace derivean::simulation::secularThermal
