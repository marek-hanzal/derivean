#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"

#include "material/constant/ThermodynamicConstants.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::simulation::secularThermal {

namespace {

[[nodiscard]] double evaluateSmoothstep(double lowerEdge, double upperEdge, double value) noexcept {
    if (upperEdge <= lowerEdge) {
        return value >= upperEdge ? 1.0 : 0.0;
    }
    const double normalized = std::clamp((value - lowerEdge) / (upperEdge - lowerEdge), 0.0, 1.0);
    return normalized * normalized * (3.0 - 2.0 * normalized);
}

} // namespace

double computeMantleMeltFraction(double mantlePotentialTemperatureKelvin) noexcept {
    return evaluateSmoothstep(mantleEffectiveSolidusTemperatureKelvin, mantleEffectiveLiquidusTemperatureKelvin,
                              mantlePotentialTemperatureKelvin);
}

double computeMantleColumnEnthalpyDerivativeJoulesPerSquareMeterKelvin(
    double mantlePotentialTemperatureKelvin, double mantleColumnMassKilogramsPerSquareMeter) noexcept {
    if (mantleColumnMassKilogramsPerSquareMeter <= 0.0 ||
        mantlePotentialTemperatureKelvin < minimumPhysicalTemperatureKelvin) {
        return 0.0;
    }
    const double sensibleCapacity =
        mantleColumnMassKilogramsPerSquareMeter * mantleSpecificHeatCapacityJoulesPerKilogramKelvin;
    if (mantlePotentialTemperatureKelvin <= mantleEffectiveSolidusTemperatureKelvin ||
        mantlePotentialTemperatureKelvin >= mantleEffectiveLiquidusTemperatureKelvin) {
        return sensibleCapacity;
    }
    constexpr double span = mantleEffectiveLiquidusTemperatureKelvin - mantleEffectiveSolidusTemperatureKelvin;
    const double normalized = (mantlePotentialTemperatureKelvin - mantleEffectiveSolidusTemperatureKelvin) / span;
    const double meltDerivative = (6.0 * normalized * (1.0 - normalized)) / span;
    return sensibleCapacity +
           mantleColumnMassKilogramsPerSquareMeter * mantleSilicateLatentHeatJoulesPerKilogram * meltDerivative;
}

bool isPlanetarySurfaceLockedUp(double meanUpperMantleMeltFraction, double meanCrustThicknessMeters,
                                double meanCrustTemperatureKelvin) noexcept {
    return meanUpperMantleMeltFraction <= magmaOceanRheologicalLockupMeltFraction ||
           (meanCrustThicknessMeters >= 1'000.0 && meanCrustTemperatureKelvin > 0.0 &&
            computeMantleMeltFraction(meanCrustTemperatureKelvin) <= magmaOceanRheologicalLockupMeltFraction);
}

double computeMantleColumnEnthalpyJoulesPerSquareMeter(double mantlePotentialTemperatureKelvin,
                                                       double mantleColumnMassKilogramsPerSquareMeter) noexcept {
    const double clampedTemperature = std::max(minimumPhysicalTemperatureKelvin, mantlePotentialTemperatureKelvin);
    // Compute specific enthalpy first and scale once by column mass so isothermal shells with distinct column masses
    // preserve specific enthalpy to <= 1 ULP without separate sensible/latent mass-multiplication rounding drift.
    const double specificEnthalpy =
        mantleSpecificHeatCapacityJoulesPerKilogramKelvin * clampedTemperature +
        mantleSilicateLatentHeatJoulesPerKilogram * computeMantleMeltFraction(clampedTemperature);
    return mantleColumnMassKilogramsPerSquareMeter * specificEnthalpy;
}

double invertMantleTemperatureFromEnthalpyKelvin(double mantleColumnEnthalpyJoulesPerSquareMeter,
                                                 double mantleColumnMassKilogramsPerSquareMeter,
                                                 double initialGuessKelvin) noexcept {
    if (mantleColumnMassKilogramsPerSquareMeter <= 0.0) {
        return minimumPhysicalTemperatureKelvin;
    }
    const double specificEnthalpy = mantleColumnEnthalpyJoulesPerSquareMeter / mantleColumnMassKilogramsPerSquareMeter;
    constexpr double minimumSpecificEnthalpy =
        mantleSpecificHeatCapacityJoulesPerKilogramKelvin * minimumPhysicalTemperatureKelvin;
    if (specificEnthalpy <= minimumSpecificEnthalpy) {
        return minimumPhysicalTemperatureKelvin;
    }

    // Outside the mush interval the specific enthalpy relation is strictly linear and mass-independent.
    constexpr double solidusSpecificEnthalpy =
        mantleSpecificHeatCapacityJoulesPerKilogramKelvin * mantleEffectiveSolidusTemperatureKelvin;
    if (specificEnthalpy <= solidusSpecificEnthalpy) {
        return specificEnthalpy / mantleSpecificHeatCapacityJoulesPerKilogramKelvin;
    }
    constexpr double liquidusSpecificEnthalpy =
        mantleSpecificHeatCapacityJoulesPerKilogramKelvin * mantleEffectiveLiquidusTemperatureKelvin +
        mantleSilicateLatentHeatJoulesPerKilogram;
    if (specificEnthalpy >= liquidusSpecificEnthalpy) {
        return (specificEnthalpy - mantleSilicateLatentHeatJoulesPerKilogram) /
               mantleSpecificHeatCapacityJoulesPerKilogramKelvin;
    }

    double lowTemperature = mantleEffectiveSolidusTemperatureKelvin;
    double highTemperature = mantleEffectiveLiquidusTemperatureKelvin;
    double estimate = (initialGuessKelvin > lowTemperature && initialGuessKelvin < highTemperature)
                          ? initialGuessKelvin
                          : 0.5 * (lowTemperature + highTemperature);
    constexpr double inverseMushSpan =
        1.0 / (mantleEffectiveLiquidusTemperatureKelvin - mantleEffectiveSolidusTemperatureKelvin);
    const double tolerance = 4.0 * std::numeric_limits<double>::epsilon() * specificEnthalpy;

    for (int iteration = 0; iteration < 48; ++iteration) {
        const double normalized = (estimate - mantleEffectiveSolidusTemperatureKelvin) * inverseMushSpan;
        const double meltFraction = normalized * normalized * (3.0 - 2.0 * normalized);
        const double value = (mantleSpecificHeatCapacityJoulesPerKilogramKelvin * estimate +
                              mantleSilicateLatentHeatJoulesPerKilogram * meltFraction) -
                             specificEnthalpy;
        if (std::abs(value) <= tolerance ||
            (highTemperature - lowTemperature) <= 4.0 * std::numeric_limits<double>::epsilon() * estimate) {
            break;
        }
        if (value < 0.0) {
            lowTemperature = estimate;
        } else {
            highTemperature = estimate;
        }
        const double meltDerivative = (6.0 * normalized * (1.0 - normalized)) * inverseMushSpan;
        const double derivative = mantleSpecificHeatCapacityJoulesPerKilogramKelvin +
                                  mantleSilicateLatentHeatJoulesPerKilogram * meltDerivative;
        const double newtonCandidate = estimate - value / derivative;
        estimate = (newtonCandidate > lowTemperature && newtonCandidate < highTemperature)
                       ? newtonCandidate
                       : 0.5 * (lowTemperature + highTemperature);
    }
    return estimate;
}

double computeMantleGeothermalHeatFluxWattsPerSquareMeter(double mantlePotentialTemperatureKelvin,
                                                          double surfaceTemperatureKelvin, double mantleMeltFraction,
                                                          double surfaceGravityMetersPerSecondSquared) noexcept {
    const auto parameters = buildMantleSurfaceExchangeParameters(mantlePotentialTemperatureKelvin, mantleMeltFraction,
                                                                 surfaceGravityMetersPerSecondSquared);
    return evaluateMantleGeothermalHeatFlux(parameters, surfaceTemperatureKelvin,
                                            std::numeric_limits<double>::infinity());
}

double computeSurfaceOutgoingLongwaveFluxWattsPerSquareMeter(double surfaceTemperatureKelvin,
                                                             double mantleMeltFraction) noexcept {
    const auto parameters = buildMantleSurfaceExchangeParameters(0.0, mantleMeltFraction);
    return evaluateSurfaceOutgoingLongwaveFlux(parameters, surfaceTemperatureKelvin);
}

double computeThermalLithosphereThicknessMeters(double mantlePotentialTemperatureKelvin,
                                                double surfaceTemperatureKelvin,
                                                double geothermalHeatFluxWattsPerSquareMeter,
                                                double surfaceGravityMetersPerSecondSquared) noexcept {
    if (!std::isfinite(mantlePotentialTemperatureKelvin) || !std::isfinite(surfaceTemperatureKelvin) ||
        !std::isfinite(geothermalHeatFluxWattsPerSquareMeter) || !std::isfinite(surfaceGravityMetersPerSecondSquared) ||
        surfaceGravityMetersPerSecondSquared < 0.0) {
        return 0.0;
    }
    const double mantleMeltFraction = computeMantleMeltFraction(mantlePotentialTemperatureKelvin);
    const double solidFraction =
        std::min(computeSolidRheologicalFraction(mantleMeltFraction),
                 computeSolidRheologicalFraction(computeMantleMeltFraction(surfaceTemperatureKelvin)));
    if (solidFraction <= 0.0) {
        return 0.0;
    }
    // Exact dT -> 0+ bare-mantle linear conductance (molecular floor k_lith / h_max plus any linear magma-ocean mush
    // convective conductance active for phi_m in (0.30, 0.40) under g > 0), guaranteeing C^0 continuity across
    // dT = +0.001 K -> 0 K -> -0.001 K without a spurious thickness jump at isothermality.
    const auto exchangeParameters = buildMantleSurfaceExchangeParameters(
        mantlePotentialTemperatureKelvin, mantleMeltFraction, surfaceGravityMetersPerSecondSquared);
    const double isothermalEffectiveConductance =
        exchangeParameters.conductiveFloorConductanceWattsPerSquareMeterKelvin +
        exchangeParameters.magmaConvectiveSlopeWattsPerSquareMeterKelvin;
    const double isothermalMaximumThicknessMeters =
        std::min(maximumThermalLithosphereThicknessMeters,
                 lithosphereThermalConductivityWattsPerMeterKelvin / isothermalEffectiveConductance);
    const double temperatureDifference = std::max(0.0, mantlePotentialTemperatureKelvin - surfaceTemperatureKelvin);
    const double minimumConductiveFlux = isothermalEffectiveConductance * temperatureDifference;
    if (temperatureDifference <= 0.0 || geothermalHeatFluxWattsPerSquareMeter <= minimumConductiveFlux) {
        return solidFraction * isothermalMaximumThicknessMeters;
    }
    const double rawConductiveThickness = (lithosphereThermalConductivityWattsPerMeterKelvin * temperatureDifference) /
                                          geothermalHeatFluxWattsPerSquareMeter;
    return solidFraction * std::clamp(rawConductiveThickness, 0.0, isothermalMaximumThicknessMeters);
}

} // namespace derivean::simulation::secularThermal
