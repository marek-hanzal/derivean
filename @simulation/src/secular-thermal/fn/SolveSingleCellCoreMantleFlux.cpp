#include "secular-thermal/fn/SolveSingleCellCoreMantleFlux.hpp"

#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/EvaluateCoreEnthalpy.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::secularThermal {

double solveSingleCellImplicitCoreFluxWattsPerSquareMeter(
    double candidateCoreTemperatureKelvin, double equilibriumMantleEnthalpyJoulesPerSquareMeter,
    double preCoreMantleEnthalpyJoulesPerSquareMeter, double preCoreMantleTemperatureKelvin,
    double conductiveSurfaceConductance, double convectiveSurfacePrefactor, double adiabaticBaseTemperatureRatio,
    const MantleLayerThermalParameters& lowerLayer, double stepDeltaSeconds, double& cubeRootSeedInOut,
    double& sensitivityToCoreTemperatureOut) noexcept {
    if (conductiveSurfaceConductance < 0.0 || convectiveSurfacePrefactor < 0.0 ||
        (conductiveSurfaceConductance == 0.0 && convectiveSurfacePrefactor == 0.0) ||
        !std::isfinite(adiabaticBaseTemperatureRatio) || adiabaticBaseTemperatureRatio <= 0.0 ||
        stepDeltaSeconds <= 0.0) {
        sensitivityToCoreTemperatureOut = 0.0;
        return 0.0;
    }

    const double initialJump =
        candidateCoreTemperatureKelvin - preCoreMantleTemperatureKelvin * adiabaticBaseTemperatureRatio;
    const double initialCapacity =
        std::max(computeMantleColumnEnthalpyDerivativeJoulesPerSquareMeterKelvin(
                     preCoreMantleTemperatureKelvin, lowerLayer.columnMassKilogramsPerSquareMeter),
                 1.0);
    const double initialCouplingRate = adiabaticBaseTemperatureRatio * stepDeltaSeconds / initialCapacity;
    const double zeroJumpSensitivity =
        conductiveSurfaceConductance / (1.0 + conductiveSurfaceConductance * initialCouplingRate);
    const double equilibriumFlux =
        (equilibriumMantleEnthalpyJoulesPerSquareMeter - preCoreMantleEnthalpyJoulesPerSquareMeter) / stepDeltaSeconds;
    if (initialJump == 0.0 || (initialJump > 0.0 && equilibriumFlux <= 0.0) ||
        (initialJump < 0.0 && equilibriumFlux >= 0.0)) {
        sensitivityToCoreTemperatureOut = zeroJumpSensitivity;
        return 0.0;
    }

    double initialJumpDerivative = 0.0;
    const double zeroFluxEvaluation = evaluateCoreMantleBoundarySurfaceFluxAndDerivative(
        initialJump, conductiveSurfaceConductance, convectiveSurfacePrefactor, cubeRootSeedInOut,
        initialJumpDerivative);
    double localCubeRoot = cubeRootSeedInOut;
    double lowFlux = initialJump > 0.0 ? 0.0 : std::max(zeroFluxEvaluation, equilibriumFlux);
    double highFlux = initialJump > 0.0 ? std::min(zeroFluxEvaluation, equilibriumFlux) : 0.0;
    double estimate =
        std::clamp(zeroFluxEvaluation / (1.0 + initialJumpDerivative * initialCouplingRate), lowFlux, highFlux);
    double lastJumpDerivative = initialJumpDerivative;
    double lastCouplingRate = initialCouplingRate;
    double warmTemperature = preCoreMantleTemperatureKelvin + estimate * stepDeltaSeconds / initialCapacity;
    const double tolerance = 1.0e-13 * std::max(std::abs(zeroFluxEvaluation), 1.0e-18);

    for (int iteration = 0; iteration < 32; ++iteration) {
        warmTemperature = invertMantleLayerTemperatureFastKelvin(
            preCoreMantleEnthalpyJoulesPerSquareMeter + estimate * stepDeltaSeconds, lowerLayer, warmTemperature);
        const double temperatureJump = candidateCoreTemperatureKelvin - warmTemperature * adiabaticBaseTemperatureRatio;
        const double evaluatedFlux = evaluateCoreMantleBoundarySurfaceFluxAndDerivative(
            temperatureJump, conductiveSurfaceConductance, convectiveSurfacePrefactor, localCubeRoot,
            lastJumpDerivative);
        const double effectiveCapacity = std::max(computeMantleColumnEnthalpyDerivativeJoulesPerSquareMeterKelvin(
                                                      warmTemperature, lowerLayer.columnMassKilogramsPerSquareMeter),
                                                  1.0);
        lastCouplingRate = adiabaticBaseTemperatureRatio * stepDeltaSeconds / effectiveCapacity;
        const double residual = estimate - evaluatedFlux;
        if (std::abs(residual) <= tolerance) {
            break;
        }
        if (residual < 0.0) {
            lowFlux = estimate;
        } else {
            highFlux = estimate;
        }
        const double newtonCandidate = estimate - residual / (1.0 + lastJumpDerivative * lastCouplingRate);
        estimate =
            (newtonCandidate > lowFlux && newtonCandidate < highFlux) ? newtonCandidate : 0.5 * (lowFlux + highFlux);
        if (highFlux - lowFlux <= 1.0e-14 * std::max({std::abs(lowFlux), std::abs(highFlux), 1.0e-18})) {
            break;
        }
    }

    sensitivityToCoreTemperatureOut = lastJumpDerivative / (1.0 + lastJumpDerivative * lastCouplingRate);
    return estimate;
}

} // namespace derivean::simulation::secularThermal
