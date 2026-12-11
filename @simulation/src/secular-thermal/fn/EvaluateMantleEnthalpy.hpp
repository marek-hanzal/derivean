#pragma once

#include "gravity/constant/StandardGravity.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/schema/MantleLayerThermalParameters.hpp"
#include "secular-thermal/schema/MantleSurfaceExchangeParameters.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::secularThermal {

// Smoothstep bulk-mantle melt fraction phi in [0, 1] across the effective solidus-liquidus interval.
[[nodiscard]] double computeMantleMeltFraction(double mantlePotentialTemperatureKelvin) noexcept;

// Specific column enthalpy per unit surface area including silicate sensible + latent heat [J/m^2].
[[nodiscard]] double computeMantleColumnEnthalpyJoulesPerSquareMeter(
    double mantlePotentialTemperatureKelvin, double mantleColumnMassKilogramsPerSquareMeter) noexcept;

// Exact inversion of computeMantleColumnEnthalpyJoulesPerSquareMeter via safeguarded Newton-bisection.
// Optional initialGuessKelvin accelerates convergence to 1-2 iterations when a nearby temperature is known.
[[nodiscard]] double invertMantleTemperatureFromEnthalpyKelvin(double mantleColumnEnthalpyJoulesPerSquareMeter,
                                                               double mantleColumnMassKilogramsPerSquareMeter,
                                                               double initialGuessKelvin = 0.0) noexcept;

// Exact derivative dH_col / dT_m [J/(m^2*K)] including silicate latent heat across [solidus, liquidus].
// Returns 0 below minimumPhysicalTemperatureKelvin where computeMantleColumnEnthalpyJoulesPerSquareMeter is clamped.
[[nodiscard]] double computeMantleColumnEnthalpyDerivativeJoulesPerSquareMeterKelvin(
    double mantlePotentialTemperatureKelvin, double mantleColumnMassKilogramsPerSquareMeter) noexcept;

// Smoothstep magma-ocean coupling weight in [0, 1] across rheological lockup [0.30, 0.55] (Solomatov 2000).
[[nodiscard]] inline double computeMagmaOceanCouplingWeight(double meltFraction) noexcept {
    const double normalized =
        std::clamp((meltFraction - magmaOceanCouplingLowerMeltFraction) /
                       (magmaOceanCouplingUpperMeltFraction - magmaOceanCouplingLowerMeltFraction),
                   0.0, 1.0);
    return normalized * normalized * (3.0 - 2.0 * normalized);
}

// Continuous crystal-framework mechanical load-bearing fraction below Solomatov (2000) rheological lockup
// (phi_lockup = 0.40): 1.0 in fully solid silicate (phi = 0) and vanishes linearly to 0.0 at phi >= 0.40.
[[nodiscard]] inline double computeSolidRheologicalFraction(double meltFraction) noexcept {
    if (!std::isfinite(meltFraction)) {
        return 0.0;
    }
    return std::clamp(1.0 - std::max(0.0, meltFraction) / magmaOceanRheologicalLockupMeltFraction, 0.0, 1.0);
}

// Read-only planetary lockup diagnostic projection (HUD / Inspector / MCP milestone; Solomatov 2000; Labrosse,
// Hernlund & Coltice 2007): true when planetary mean upper-mantle melt fraction is at or below rheological lockup
// (phi <= 0.40) OR the planet carries a solidified surface crust (>= 1 km mean thickness with solid crust melt
// fraction <= 0.40). Never gates authoritative local plate, crust, or isostasy physics.
[[nodiscard]] bool isPlanetarySurfaceLockedUp(double meanUpperMantleMeltFraction, double meanCrustThicknessMeters,
                                              double meanCrustTemperatureKelvin) noexcept;

// Precomputes hoisted enthalpy-temperature conversion parameters for one silicate mantle layer.
[[nodiscard]] inline MantleLayerThermalParameters buildMantleLayerThermalParameters(
    double columnMassKilogramsPerSquareMeter) noexcept {
    const double sensibleCapacity =
        columnMassKilogramsPerSquareMeter * mantleSpecificHeatCapacityJoulesPerKilogramKelvin;
    return MantleLayerThermalParameters{
        .columnMassKilogramsPerSquareMeter = columnMassKilogramsPerSquareMeter,
        .sensibleHeatCapacityJoulesPerSquareMeterKelvin = sensibleCapacity,
        .inverseSensibleHeatCapacitySquareMeterKelvinPerJoule = sensibleCapacity > 0.0 ? (1.0 / sensibleCapacity) : 0.0,
        .totalLatentHeatJoulesPerSquareMeter =
            columnMassKilogramsPerSquareMeter * mantleSilicateLatentHeatJoulesPerKilogram,
        .solidusEnthalpyJoulesPerSquareMeter = computeMantleColumnEnthalpyJoulesPerSquareMeter(
            mantleEffectiveSolidusTemperatureKelvin, columnMassKilogramsPerSquareMeter),
        .liquidusEnthalpyJoulesPerSquareMeter = computeMantleColumnEnthalpyJoulesPerSquareMeter(
            mantleEffectiveLiquidusTemperatureKelvin, columnMassKilogramsPerSquareMeter),
    };
}

// Fast-path temperature inversion using linear branches outside [solidus, liquidus] and warm-started Newton in mush.
// Evaluates the linear branches strictly from specific enthalpy `h = H / m` so `T(h)` is single-valued, monotone,
// and free of mass-dependent FP64 rounding sign inversions between upper and lower mantle shells.
[[nodiscard]] inline double invertMantleLayerTemperatureFastKelvin(double enthalpyJoulesPerSquareMeter,
                                                                   const MantleLayerThermalParameters& layer,
                                                                   double warmGuessKelvin) noexcept {
    if (layer.columnMassKilogramsPerSquareMeter <= 0.0 ||
        layer.inverseSensibleHeatCapacitySquareMeterKelvinPerJoule <= 0.0) {
        return minimumPhysicalTemperatureKelvin;
    }
    const double specificEnthalpy = enthalpyJoulesPerSquareMeter / layer.columnMassKilogramsPerSquareMeter;
    if (enthalpyJoulesPerSquareMeter <= layer.solidusEnthalpyJoulesPerSquareMeter) {
        return std::max(minimumPhysicalTemperatureKelvin,
                        specificEnthalpy / mantleSpecificHeatCapacityJoulesPerKilogramKelvin);
    }
    if (enthalpyJoulesPerSquareMeter >= layer.liquidusEnthalpyJoulesPerSquareMeter) {
        return (specificEnthalpy - mantleSilicateLatentHeatJoulesPerKilogram) /
               mantleSpecificHeatCapacityJoulesPerKilogramKelvin;
    }
    return invertMantleTemperatureFromEnthalpyKelvin(enthalpyJoulesPerSquareMeter,
                                                     layer.columnMassKilogramsPerSquareMeter, warmGuessKelvin);
}

// Precomputes hoisted single-owner constitutive coefficients for fixed (mantlePotentialTemperature, meltFraction, g).
// Buoyancy-driven solid-state convection scales as (g / g_n)^beta (Ra proportional to g) and turbulent magma-ocean
// convection scales as (g / g_n)^(1/3) (Ra^(1/3)); at g = 0 both vanish smoothly, leaving pure Fourier conduction
// k_lith / h_max across the maximum lithosphere thickness.
[[nodiscard]] inline MantleSurfaceExchangeParameters buildMantleSurfaceExchangeParameters(
    double mantlePotentialTemperatureKelvin, double mantleMeltFraction,
    double surfaceGravityMetersPerSecondSquared = gravity::standardGravityMetersPerSecondSquared) noexcept {
    const double clampedMelt = std::clamp(mantleMeltFraction, 0.0, 1.0);
    const double opticalDepth = magmaOceanVolatileOpticalDepth * clampedMelt * clampedMelt;
    const double radiativeTransmission = 1.0 / (1.0 + 0.75 * opticalDepth);

    const double gravityRatio =
        (std::isfinite(surfaceGravityMetersPerSecondSquared) && surfaceGravityMetersPerSecondSquared > 0.0)
            ? (surfaceGravityMetersPerSecondSquared / gravity::standardGravityMetersPerSecondSquared)
            : 0.0;
    const double solidGravityScale =
        gravityRatio > 0.0 ? (gravityRatio == 1.0 ? 1.0 : std::pow(gravityRatio, solidMantleViscosityNusseltExponent))
                           : 0.0;
    const double magmaGravityScale = gravityRatio > 0.0 ? (gravityRatio == 1.0 ? 1.0 : std::cbrt(gravityRatio)) : 0.0;

    // Arrhenius solid-state mantle convection in parallel with molecular conductive floor (Korenaga 2008;
    // Schubert, Turcotte & Olson 2001): calibrated so total flux at (1,600 K, 288 K, g_n) equals 0.085 W/m^2 exactly.
    constexpr double conductiveFloorConductance =
        lithosphereThermalConductivityWattsPerMeterKelvin / maximumThermalLithosphereThicknessMeters;
    const double safeMantleTemperature = std::max(mantlePotentialTemperatureKelvin, 300.0);
    constexpr double referenceDifference =
        solidMantleReferencePotentialTemperatureKelvin - solidMantleReferenceSurfaceTemperatureKelvin;
    constexpr double convectiveReferenceExcessFlux = std::max(
        0.0, solidMantleReferenceHeatFluxWattsPerSquareMeter - conductiveFloorConductance * referenceDifference);
    const double arrheniusExponent =
        std::clamp(mantleActivationTemperatureKelvin *
                       (1.0 / solidMantleReferencePotentialTemperatureKelvin - 1.0 / safeMantleTemperature),
                   -30.0, 20.0);
    const double solidFluxPrefactor = convectiveReferenceExcessFlux * solidGravityScale *
                                      std::exp(solidMantleViscosityNusseltExponent * arrheniusExponent);

    // Turbulent magma-ocean convective coupling above the rheological lockup threshold (Solomatov 2000).
    const double magmaCouplingWeight = computeMagmaOceanCouplingWeight(clampedMelt);

    return MantleSurfaceExchangeParameters{
        .mantlePotentialTemperatureKelvin = mantlePotentialTemperatureKelvin,
        .radiativeCoefficientWattsPerSquareMeterKelvinFourth =
            bareSilicateEmissivity * material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
            radiativeTransmission,
        .conductiveFloorConductanceWattsPerSquareMeterKelvin = conductiveFloorConductance,
        .solidFluxPrefactorWattsPerSquareMeter = solidFluxPrefactor,
        .solidFluxExponent = 1.0 + solidMantleViscosityNusseltExponent,
        .inverseReferenceTemperatureDifferenceKelvin = 1.0 / referenceDifference,
        .magmaConvectiveSlopeWattsPerSquareMeterKelvin =
            magmaOceanConvectiveTransferCoefficientWattsPerSquareMeterKelvin * magmaCouplingWeight * magmaGravityScale,
    };
}

// Evaluates signed bare-mantle upward heat flux q(dT) [W/m^2] and optional dq/d(dT) >= 0 for dT = T_m - T_s:
// bidirectional Fourier conduction across the conductive floor for both signs of dT, plus strictly upward
// solid-state Arrhenius and magma-ocean convective transfer for unstable dT > 0.
[[nodiscard]] inline double evaluateBareMantleHeatFluxForTemperatureDifference(
    const MantleSurfaceExchangeParameters& parameters, double temperatureDifferenceKelvin,
    double* temperatureDifferenceDerivativeOut = nullptr) noexcept {
    if (temperatureDifferenceKelvin <= 0.0) {
        if (temperatureDifferenceDerivativeOut != nullptr) {
            *temperatureDifferenceDerivativeOut = parameters.conductiveFloorConductanceWattsPerSquareMeterKelvin;
        }
        return parameters.conductiveFloorConductanceWattsPerSquareMeterKelvin * temperatureDifferenceKelvin;
    }
    const double normalizedDifference =
        temperatureDifferenceKelvin * parameters.inverseReferenceTemperatureDifferenceKelvin;
    const double linearSlope = parameters.conductiveFloorConductanceWattsPerSquareMeterKelvin +
                               parameters.magmaConvectiveSlopeWattsPerSquareMeterKelvin;
    const double solidFlux = parameters.solidFluxPrefactorWattsPerSquareMeter > 0.0
                                 ? (parameters.solidFluxPrefactorWattsPerSquareMeter *
                                    std::pow(normalizedDifference, parameters.solidFluxExponent))
                                 : 0.0;
    if (temperatureDifferenceDerivativeOut != nullptr) {
        const double solidDerivative =
            parameters.solidFluxPrefactorWattsPerSquareMeter > 0.0
                ? (parameters.solidFluxExponent * parameters.solidFluxPrefactorWattsPerSquareMeter *
                   std::pow(normalizedDifference, parameters.solidFluxExponent - 1.0) *
                   parameters.inverseReferenceTemperatureDifferenceKelvin)
                : 0.0;
        *temperatureDifferenceDerivativeOut = linearSlope + solidDerivative;
    }
    return linearSlope * temperatureDifferenceKelvin + solidFlux;
}

// Single-owner mantle-to-surface geothermal flux [W/m^2] and optional -dq/dT_surface >= 0 from hoisted parameters.
[[nodiscard]] inline double evaluateMantleGeothermalHeatFlux(
    const MantleSurfaceExchangeParameters& parameters, double surfaceTemperatureKelvin,
    double maximumAllowableFluxWattsPerSquareMeter,
    double* negativeSurfaceTemperatureDerivativeOut = nullptr) noexcept {
    const double temperatureDifference =
        std::max(0.0, parameters.mantlePotentialTemperatureKelvin - surfaceTemperatureKelvin);
    if (temperatureDifference <= 0.0 || maximumAllowableFluxWattsPerSquareMeter <= 0.0) {
        if (negativeSurfaceTemperatureDerivativeOut != nullptr) {
            *negativeSurfaceTemperatureDerivativeOut = 0.0;
        }
        return 0.0;
    }

    double slope = 0.0;
    const double rawFlux = evaluateBareMantleHeatFluxForTemperatureDifference(
        parameters, temperatureDifference, negativeSurfaceTemperatureDerivativeOut != nullptr ? &slope : nullptr);
    if (rawFlux >= maximumAllowableFluxWattsPerSquareMeter) {
        if (negativeSurfaceTemperatureDerivativeOut != nullptr) {
            *negativeSurfaceTemperatureDerivativeOut = 0.0;
        }
        return maximumAllowableFluxWattsPerSquareMeter;
    }
    if (negativeSurfaceTemperatureDerivativeOut != nullptr) {
        *negativeSurfaceTemperatureDerivativeOut = slope;
    }
    return rawFlux;
}

// Single-owner volatile-blanketed surface outgoing longwave flux [W/m^2] and optional dF/dT_surface >= 0.
[[nodiscard]] inline double evaluateSurfaceOutgoingLongwaveFlux(
    const MantleSurfaceExchangeParameters& parameters, double surfaceTemperatureKelvin,
    double* surfaceTemperatureDerivativeOut = nullptr) noexcept {
    const double clampedTemperature = std::max(minimumPhysicalTemperatureKelvin, surfaceTemperatureKelvin);
    const double temperatureSquared = clampedTemperature * clampedTemperature;
    constexpr double spaceTemperatureSquared = minimumPhysicalTemperatureKelvin * minimumPhysicalTemperatureKelvin;
    const double netTemperatureFourth =
        std::max(0.0, temperatureSquared * temperatureSquared - spaceTemperatureSquared * spaceTemperatureSquared);
    const double outgoingFlux = parameters.radiativeCoefficientWattsPerSquareMeterKelvinFourth * netTemperatureFourth;
    if (surfaceTemperatureDerivativeOut != nullptr) {
        *surfaceTemperatureDerivativeOut = surfaceTemperatureKelvin >= minimumPhysicalTemperatureKelvin
                                               ? (4.0 * parameters.radiativeCoefficientWattsPerSquareMeterKelvinFourth *
                                                  temperatureSquared * clampedTemperature)
                                               : 0.0;
    }
    return outgoingFlux;
}

// Convenience single-point wrappers backed directly by the hoisted single-owner constitutive evaluators.
[[nodiscard]] double computeMantleGeothermalHeatFluxWattsPerSquareMeter(
    double mantlePotentialTemperatureKelvin, double surfaceTemperatureKelvin, double mantleMeltFraction,
    double surfaceGravityMetersPerSecondSquared = gravity::standardGravityMetersPerSecondSquared) noexcept;

[[nodiscard]] double computeSurfaceOutgoingLongwaveFluxWattsPerSquareMeter(double surfaceTemperatureKelvin,
                                                                           double mantleMeltFraction) noexcept;

// Conductive thermal lithosphere thickness diagnostic h_lith = solidFraction * k * (T_m - T_s) / q_geo [m],
// matching the exact dT -> 0+ bare-mantle conductance limit continuously at every (T_m, g).
[[nodiscard]] double computeThermalLithosphereThicknessMeters(
    double mantlePotentialTemperatureKelvin, double surfaceTemperatureKelvin,
    double geothermalHeatFluxWattsPerSquareMeter,
    double surfaceGravityMetersPerSecondSquared = gravity::standardGravityMetersPerSecondSquared) noexcept;

} // namespace derivean::simulation::secularThermal
