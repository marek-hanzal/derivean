#include "rheology/fn/ShearViscosity.hpp"

#include "rheology/constant/RheologyConstants.hpp"
#include "rheology/fn/MeltMobility.hpp"
#include "rheology/fn/ShearViscosityInternal.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::rheology {

namespace detail {

double computeHighPressureCreepLogMultiplier(double pressurePascals, double transitionPressurePascals,
                                             double transitionWidthPascals, double viscosityMultiplier) noexcept {
    if (!std::isfinite(pressurePascals) || !std::isfinite(transitionPressurePascals) ||
        !(transitionPressurePascals > 0.0) || !std::isfinite(viscosityMultiplier) || !(viscosityMultiplier > 1.0)) {
        return 0.0;
    }
    const double safePressure = std::max(0.0, pressurePascals);
    const double safeWidth = (std::isfinite(transitionWidthPascals) && transitionWidthPascals > 0.0)
                                 ? transitionWidthPascals
                                 : (0.08 * transitionPressurePascals);
    const double transitionPhase =
        0.5 * (1.0 + exactErrorFunctionFastPath((safePressure - transitionPressurePascals) / safeWidth));
    if (!(transitionPhase > 0.0)) {
        return 0.0;
    }
    return transitionPhase * thermodynamics::evaluateChebyshevNaturalLogarithm(viscosityMultiplier);
}

} // namespace detail

double computePressureTemperatureCreepViscosityPascalSeconds(double referenceViscosityPascalSeconds,
                                                             double pressurePascals, double temperatureKelvin,
                                                             double activationEnergyJoulesPerMole,
                                                             double activationVolumeCubicMetersPerMole,
                                                             double referenceTemperatureKelvin,
                                                             double referencePressurePascals) noexcept {
    if (!std::isfinite(referenceViscosityPascalSeconds) || !(referenceViscosityPascalSeconds > 0.0)) {
        return 0.0;
    }
    if (!std::isfinite(pressurePascals) || !std::isfinite(temperatureKelvin) ||
        !std::isfinite(activationEnergyJoulesPerMole) || !std::isfinite(activationVolumeCubicMetersPerMole) ||
        !std::isfinite(referenceTemperatureKelvin) || !(referenceTemperatureKelvin > 0.0) ||
        !std::isfinite(referencePressurePascals)) {
        return std::min(referenceViscosityPascalSeconds, maximumShearViscosityPascalSeconds);
    }
    const double safePressure = std::max(0.0, pressurePascals);
    const double safeReferencePressure = std::max(0.0, referencePressurePascals);
    const double safeTemperature = std::max(temperatureKelvin, minimumArrheniusTemperatureKelvin);
    const double enthalpyTerm = activationEnergyJoulesPerMole + safePressure * activationVolumeCubicMetersPerMole;
    const double referenceEnthalpyTerm =
        activationEnergyJoulesPerMole + safeReferencePressure * activationVolumeCubicMetersPerMole;
    const double rawExponent =
        (enthalpyTerm / (molarGasConstantJoulesPerMoleKelvin * safeTemperature)) -
        (referenceEnthalpyTerm / (molarGasConstantJoulesPerMoleKelvin * referenceTemperatureKelvin));
    const double clampedExponent =
        std::clamp(rawExponent, minimumSolidArrheniusExponent, maximumSolidArrheniusExponent);
    const double scaled =
        referenceViscosityPascalSeconds * thermodynamics::evaluateChebyshevExponential(clampedExponent);
    if (!std::isfinite(scaled)) {
        return maximumShearViscosityPascalSeconds;
    }
    return std::min(scaled, maximumShearViscosityPascalSeconds);
}

} // namespace derivean::simulation::rheology
