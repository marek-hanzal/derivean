// Cohesive volatile saturation vapor-pressure and sensible/latent enthalpy catalog (254 lines): owns IAPWS-95 H2O,
// Murphy & Koop (2005) sublimation, Stewart & Mukhopadhyay rock-vapor, and atmosphere/volatile reservoir heat balance.
#pragma once

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/schema/PlanetAtmosphereState.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::simulation::columnAtmosphere {

// Saturation vapor pressure of H2O [Pa]:
// - [273.16, 647.096] K: Wagner & Pruss (2002) IAPWS-95 Eq. 2.5 (within 0.025% of measurements).
// - [110, 273.16) K:     Murphy & Koop (2005) Eq. 7 hexagonal water ice sublimation curve.
// - < 110 K:             Continuous Clausius-Clapeyron continuation down to cosmic microwave background temperature.
// - >= 647.096 K:        Supercritical fluid (+infinity; no liquid condensation boundary).
[[nodiscard]] inline double computeWaterSaturationVaporPressurePascals(double temperatureKelvin) noexcept {
    if (!std::isfinite(temperatureKelvin) || !(temperatureKelvin > 0.0)) {
        return 0.0;
    }
    if (temperatureKelvin >= waterCriticalPointTemperatureKelvin) {
        return std::numeric_limits<double>::infinity();
    }
    if (temperatureKelvin >= waterTriplePointTemperatureKelvin) {
        const double criticalTemperature = waterCriticalPointTemperatureKelvin;
        const double reducedComplement = std::clamp(1.0 - temperatureKelvin / criticalTemperature, 0.0, 1.0);
        const double rootComplement = std::sqrt(reducedComplement);
        const double cubeComplement = reducedComplement * reducedComplement * reducedComplement;
        const double fourthComplement = cubeComplement * reducedComplement;
        const double polynomial = (-7.85951783 * reducedComplement) +
                                  (1.84408259 * reducedComplement * rootComplement) + (-11.7866497 * cubeComplement) +
                                  (22.6807411 * cubeComplement * rootComplement) + (-15.9618719 * fourthComplement) +
                                  (1.80122502 * fourthComplement * cubeComplement * rootComplement);
        const double logRatio = (criticalTemperature / temperatureKelvin) * polynomial;
        return waterCriticalPointPressurePascals * std::exp(std::clamp(logRatio, -80.0, 0.0));
    }
    if (temperatureKelvin >= 110.0) {
        const double logPressure = 9.550426 - (5723.265 / temperatureKelvin) + (3.53068 * std::log(temperatureKelvin)) -
                                   (0.00728332 * temperatureKelvin);
        return std::exp(std::clamp(logPressure, -120.0, 20.0));
    }
    constexpr double anchorTemperature = 110.0;
    const double anchorLogPressure = 9.550426 - (5723.265 / anchorTemperature) +
                                     (3.53068 * std::log(anchorTemperature)) - (0.00728332 * anchorTemperature);
    const double anchorSlope =
        5723.265 + 3.53068 * anchorTemperature - 0.00728332 * anchorTemperature * anchorTemperature;
    const double logPressure =
        anchorLogPressure - anchorSlope * ((1.0 / temperatureKelvin) - (1.0 / anchorTemperature));
    return std::exp(std::clamp(logPressure, -200.0, 20.0));
}

// Continuous regularized Watson (1943) / IAPWS-95 latent heat of vaporization L_v(T) [J/kg]: exact 2.2564 MJ/kg at
// 373.15 K, vanishes continuously at T_c = 647.096 K with bounded critical-point derivative so condensed specific heat
// dh_cond/dT = c_p,vap - dL_v/dT remains strictly finite and positive up to T_c.
[[nodiscard]] inline double computeWaterLatentHeatOfVaporizationJoulesPerKilogram(double temperatureKelvin) noexcept {
    if (!std::isfinite(temperatureKelvin) || temperatureKelvin >= waterCriticalPointTemperatureKelvin) {
        return 0.0;
    }
    const double clampedTemperature = std::max(temperatureKelvin, 0.0);
    const double reducedDistance =
        std::max(0.0, (waterCriticalPointTemperatureKelvin - clampedTemperature) /
                          (waterCriticalPointTemperatureKelvin - waterBoilingPointTemperatureKelvin));
    const double offsetPower = std::pow(waterWatsonRegularizationOffset, waterWatsonLatentHeatExponent);
    const double normalization =
        std::pow(1.0 + waterWatsonRegularizationOffset, waterWatsonLatentHeatExponent) - offsetPower;
    const double scaledPower =
        std::pow(reducedDistance + waterWatsonRegularizationOffset, waterWatsonLatentHeatExponent) - offsetPower;
    return waterLatentHeatAtBoilingJoulesPerKilogram * std::max(0.0, scaledPower / normalization);
}

// Continuous specific enthalpy of water vapor / supercritical fluid [J/kg] with strictly positive constant vapor heat
// capacity c_p,vap = 1996 J/(kg*K) across all temperatures (zero unphysical negative c_p near T_c).
[[nodiscard]] inline double computeWaterVaporSpecificEnthalpyJoulesPerKilogram(double temperatureKelvin) noexcept {
    const double clampedTemperature = std::max(temperatureKelvin, 0.0);
    return waterVaporEnthalpyZeroOffsetJoulesPerKilogram +
           waterVaporSpecificHeatJoulesPerKilogramKelvin * clampedTemperature;
}

// Continuous specific enthalpy of condensed liquid/ice surface water [J/kg], satisfying h_vap(T) - h_cond(T) == L_v(T)
// for all T <= T_c with strictly positive dh_cond/dT everywhere and exact 0 J/kg phase-boundary jump at T_c = 647.096
// K.
[[nodiscard]] inline double computeCondensedWaterSpecificEnthalpyJoulesPerKilogram(double temperatureKelvin) noexcept {
    const double clampedTemperature = std::max(temperatureKelvin, 0.0);
    const double vaporEnthalpy = computeWaterVaporSpecificEnthalpyJoulesPerKilogram(clampedTemperature);
    if (clampedTemperature >= waterCriticalPointTemperatureKelvin) {
        return vaporEnthalpy;
    }
    return std::max(0.0, vaporEnthalpy - computeWaterLatentHeatOfVaporizationJoulesPerKilogram(clampedTemperature));
}

// Continuous specific enthalpy of dissolved mantle water (OH- in silicate melt/mantle) [J/kg] sharing the exact same
// enthalpy zero-point datum as atmospheric H2O vapor & condensed water, eliminating the spurious +3.45 MJ/kg datum
// jump during magma-ocean exsolution and volcanic outgassing while retaining the physical ~0.20 MJ/kg exsolution
// enthalpy (Silver & Stolper 1989; Zhang 1999) and supercritical-matched partial specific heat (cf. Ochs & Lange 1999).
[[nodiscard]] inline double computeMantleDissolvedWaterSpecificEnthalpyJoulesPerKilogram(
    double mantleTemperatureKelvin) noexcept {
    const double clampedTemperature = std::max(mantleTemperatureKelvin, 0.0);
    return std::max(0.0,
                    waterVaporEnthalpyZeroOffsetJoulesPerKilogram - mantleWaterExsolutionEnthalpyJoulesPerKilogram) +
           waterVaporSpecificHeatJoulesPerKilogramKelvin * clampedTemperature;
}

// Three-parameter Kirchhoff-Clausius-Clapeyron silicate vapor saturation pressure [Pa] anchored to Stewart et al.
// (2019) M-ANEOS forsterite liquid-vapor table (2389.37 K -> 55.3708 Pa, 3375.69 K -> 100.0 kPa, 4491.35 K ->
// 5.30295 MPa; verified <= 5.1% across held-out rows in 2350..4600 K including 3973.94 K -> 1.1313 MPa).
[[nodiscard]] inline double computeSilicateSaturationVaporPressurePascals(double temperatureKelvin) noexcept {
    if (!std::isfinite(temperatureKelvin) || temperatureKelvin < 1200.0) {
        return 0.0;
    }
    const double exponent =
        std::clamp(silicateVaporKirchhoffIntercept - (silicateVaporKirchhoffSlopeKelvin / temperatureKelvin) +
                       (silicateVaporKirchhoffLogTerm * std::log(temperatureKelvin)),
                   -60.0, 22.0);
    return std::exp(exponent);
}

// Kirchhoff-consistent specific enthalpy of silicate rock vapor [J/kg] anchored at 2500 K with L_v = 8.96 MJ/kg above
// molten basalt crust specific enthalpy so rock-rain condensation closes energy identically.
[[nodiscard]] inline double computeSilicateVaporSpecificEnthalpyJoulesPerKilogram(double temperatureKelvin) noexcept {
    const double referenceCrustEnthalpy =
        planetColumns::crustSpecificEnthalpyJoulesPerKilogram(silicateVaporReferenceTemperatureKelvin, 0.0, 0.0);
    const double vaporOffset =
        referenceCrustEnthalpy + silicateVaporLatentHeatJoulesPerKilogram -
        silicateVaporSpecificHeatJoulesPerKilogramKelvin * silicateVaporReferenceTemperatureKelvin;
    return silicateVaporSpecificHeatJoulesPerKilogramKelvin * std::max(temperatureKelvin, 0.0) + vaporOffset;
}

// Hydrostatic column-averaged H2O vapor mass fraction multiplier relative to surface saturation (Pierrehumbert 2010
// Ch. 2.7): minor steam in a dry background atmosphere has a compressed scale height (~0.35x dry air), tapering
// smoothly to 1.0 as water vapor dominates or approaches the 22.064 MPa critical point (~543..647.096 K) so there is
// no subcritical-to-supercritical pressure flash jump at T_c.
[[nodiscard]] inline double computeWaterVaporColumnCompressionFactor(double dryAtmospherePressurePascals,
                                                                     double waterSaturationPressurePascals) noexcept {
    if (!std::isfinite(waterSaturationPressurePascals)) {
        return 1.0;
    }
    const double clampedDry = std::max(dryAtmospherePressurePascals, 0.0);
    const double clampedSaturation = std::max(waterSaturationPressurePascals, 0.0);
    const double denominator = clampedDry + clampedSaturation;
    const double baseFactor = denominator > 0.0 ? ((0.35 * clampedDry + clampedSaturation) / denominator) : 1.0;
    const double criticalTaperStartPressure = 0.25 * waterCriticalPointPressurePascals;
    const double criticalTaper =
        math::evaluateSmoothStep(criticalTaperStartPressure, waterCriticalPointPressurePascals, clampedSaturation);
    return baseFactor + (1.0 - baseFactor) * criticalTaper;
}

// Exact closed-form hydrostatic Dalton gas mass [kg] of a condensable species (H2O or silicate vapor) whose
// mole-fraction partial pressure equals targetPartialPressurePascals:
//   x_s * P_total = ((m_s / mu_s) / (n_other + m_s / mu_s)) * ((M_other + m_s) * g / A) = p_target
// Reduces to m_s^2 + (M_other - p*) * m_s - mu_s * n_other * p* = 0 with p* = p_target * A / g.
// Uses cancellation-free rationalized root when M_other >= p* so trace vapor solutions retain full float64 precision.
[[nodiscard]] inline double solveDaltonSpeciesMassForPartialPressureKilograms(
    double otherMassKilograms, double otherMoles, double speciesMolarMassKilogramsPerMole,
    double targetPartialPressurePascals, double surfaceAreaSquareMeters,
    double surfaceGravityMetersPerSecondSquared) noexcept {
    if (!std::isfinite(targetPartialPressurePascals) || !(targetPartialPressurePascals > 0.0) ||
        !(speciesMolarMassKilogramsPerMole > 0.0) || !(surfaceAreaSquareMeters > 0.0) ||
        !(surfaceGravityMetersPerSecondSquared > 0.0)) {
        return 0.0;
    }
    const double clampedOtherMass = std::max(otherMassKilograms, 0.0);
    const double clampedOtherMoles = std::max(otherMoles, 0.0);
    const double pressureMassEquivalent =
        targetPartialPressurePascals * (surfaceAreaSquareMeters / surfaceGravityMetersPerSecondSquared);
    if (!(clampedOtherMass > 0.0) || !(clampedOtherMoles > 0.0)) {
        return pressureMassEquivalent;
    }
    const double linearTerm = clampedOtherMass - pressureMassEquivalent;
    const double constantTerm = speciesMolarMassKilogramsPerMole * clampedOtherMoles * pressureMassEquivalent;
    const double rootDiscriminant = std::sqrt(std::max(linearTerm * linearTerm + 4.0 * constantTerm, 0.0));
    if (linearTerm >= 0.0) {
        const double denominator = linearTerm + rootDiscriminant;
        return denominator > 0.0 ? std::max(0.0, (2.0 * constantTerm) / denominator) : 0.0;
    }
    return std::max(0.0, 0.5 * (-linearTerm + rootDiscriminant));
}

// Convenience wrapper specializing solveDaltonSpeciesMassForPartialPressureKilograms for atmospheric H2O vapor.
[[nodiscard]] inline double solveDaltonSaturatedWaterVaporMassKilograms(
    double dryMassKilograms, double dryMoles, double targetWaterPartialPressurePascals, double surfaceAreaSquareMeters,
    double surfaceGravityMetersPerSecondSquared) noexcept {
    return solveDaltonSpeciesMassForPartialPressureKilograms(dryMassKilograms, dryMoles, waterMolarMassKilogramsPerMole,
                                                             targetWaterPartialPressurePascals, surfaceAreaSquareMeters,
                                                             surfaceGravityMetersPerSecondSquared);
}

// Exact target sensible internal energy [J] of mantle-dissolved volatile reservoirs at T_mantle.
[[nodiscard]] inline double computeMantleVolatileTargetEnergyJoules(const PlanetAtmosphereState& state,
                                                                    double meanMantleTemperatureKelvin) noexcept {
    const double clampedMantle = std::max(meanMantleTemperatureKelvin, 1.0);
    const double mantleWaterEnergy =
        state.mantleWaterMassKilograms * computeMantleDissolvedWaterSpecificEnthalpyJoulesPerKilogram(clampedMantle);
    const double mantleDryVolatileMass = state.mantleCarbonDioxideMassKilograms + state.mantleNitrogenMassKilograms;
    const double mantleDryVolatileEnergy =
        mantleDryVolatileMass * mantleDissolvedVolatileSpecificHeatJoulesPerKilogramKelvin * clampedMantle;
    return mantleWaterEnergy + mantleDryVolatileEnergy;
}

// Exact target sensible + latent internal energy [J] of surface-condensed and atmospheric volatile reservoirs at
// T_surf, subtracting exact Ice Ih latent heat of fusion (Feistel & Wagner 2006: L_f = 333.55 kJ/kg) for frozen
// surface sea ice so sublimation obeys Hess's law (L_s = L_v + L_f) identically.
[[nodiscard]] inline double computeSurfaceVolatileTargetEnergyJoules(
    const PlanetAtmosphereState& state, double meanSurfaceTemperatureKelvin,
    double spatialSurfaceWaterMassKilograms = 0.0, double spatialSurfaceIceMassKilograms = 0.0,
    double spatialVegetationCarbonMassKilograms = 0.0, double spatialCrustalPoreFluidMassKilograms = 0.0) noexcept {
    const double clampedSurface = std::max(meanSurfaceTemperatureKelvin, 1.0);
    const double carbonateEnergy = state.crustCarbonateCarbonDioxideMassKilograms *
                                   crustalCarbonateSpecificHeatJoulesPerKilogramKelvin * clampedSurface;
    const double freeCondensedSurfaceWaterMass =
        std::max(0.0, state.condensedSurfaceWaterMassKilograms) + std::max(0.0, spatialSurfaceWaterMassKilograms);
    const double totalCondensedSurfaceWaterMass =
        freeCondensedSurfaceWaterMass + std::max(0.0, spatialCrustalPoreFluidMassKilograms);
    const double liquidWaterEnergy =
        totalCondensedSurfaceWaterMass * computeCondensedWaterSpecificEnthalpyJoulesPerKilogram(clampedSurface);
    const double clampedIceMass = std::clamp(spatialSurfaceIceMassKilograms, 0.0, freeCondensedSurfaceWaterMass);
    const double fusionEnthalpyOffset =
        std::min(clampedIceMass * waterLatentHeatOfFusionJoulesPerKilogram, liquidWaterEnergy);
    const double condensedWaterEnergy = liquidWaterEnergy - fusionEnthalpyOffset;
    const double waterVaporEnergy =
        state.atmosphericWaterVaporMassKilograms * computeWaterVaporSpecificEnthalpyJoulesPerKilogram(clampedSurface);
    const double carbonDioxideEnergy = state.atmosphericCarbonDioxideMassKilograms *
                                       carbonDioxideGasSpecificHeatJoulesPerKilogramKelvin * clampedSurface;
    const double nitrogenEnergy =
        state.atmosphericNitrogenMassKilograms * nitrogenGasSpecificHeatJoulesPerKilogramKelvin * clampedSurface;
    const double oxygenEnergy =
        state.atmosphericOxygenMassKilograms * oxygenGasSpecificHeatJoulesPerKilogramKelvin * clampedSurface;
    const double crustalOxidizedOxygenEnergy = state.crustalOxidizedOxygenMassKilograms *
                                               crustalOxidizedOxygenSpecificHeatJoulesPerKilogramKelvin *
                                               clampedSurface;
    const double organicCarbonEnergy =
        (state.buriedOrganicCarbonMassKilograms + std::max(0.0, spatialVegetationCarbonMassKilograms)) *
        organicCarbonSpecificHeatJoulesPerKilogramKelvin * clampedSurface;
    const double silicateVaporEnergy = state.atmosphericSilicateVaporMassKilograms *
                                       computeSilicateVaporSpecificEnthalpyJoulesPerKilogram(clampedSurface);
    return carbonateEnergy + condensedWaterEnergy + waterVaporEnergy + carbonDioxideEnergy + nitrogenEnergy +
           oxygenEnergy + crustalOxidizedOxygenEnergy + organicCarbonEnergy + silicateVaporEnergy;
}

// Target sensible + latent internal energy [J] of all volatile, atmosphere, and organic reservoirs at (T_surf, T_m).
[[nodiscard]] inline double computeVolatileReservoirTargetEnergyJoules(
    const PlanetAtmosphereState& state, double meanSurfaceTemperatureKelvin, double meanMantleTemperatureKelvin,
    double spatialSurfaceWaterMassKilograms = 0.0, double spatialSurfaceIceMassKilograms = 0.0,
    double spatialVegetationCarbonMassKilograms = 0.0, double spatialCrustalPoreFluidMassKilograms = 0.0) noexcept {
    return computeMantleVolatileTargetEnergyJoules(state, meanMantleTemperatureKelvin) +
           computeSurfaceVolatileTargetEnergyJoules(
               state, meanSurfaceTemperatureKelvin, spatialSurfaceWaterMassKilograms, spatialSurfaceIceMassKilograms,
               spatialVegetationCarbonMassKilograms, spatialCrustalPoreFluidMassKilograms);
}

} // namespace derivean::simulation::columnAtmosphere
