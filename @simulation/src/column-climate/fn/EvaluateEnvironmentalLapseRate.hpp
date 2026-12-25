#pragma once

#include "atmosphere-state/constant/AtmosphereConstants.hpp"
#include "atmosphere-state/schema/PlanetAtmosphereState.hpp"
#include "column-climate/constant/ColumnClimateConstants.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "math/fn/Smoothstep.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::columnClimate {

// Equilibrium terrestrial snow/ice cover, temperate/polar glacier cover fractions in [0, 1], and net positive snowfall
// mass balance [m/s] (water-equivalent) for subglacial ice discharge.
struct TerrestrialCryosphereEquilibrium {
    float equilibriumSnowIceFraction = 0.0f;
    float equilibriumGlacierFraction = 0.0f;
    double netSnowfallMassBalanceMetersPerSecond = 0.0;
};

// Mass-weighted atmospheric constant-pressure specific heat capacity c_p [J/(kg*K)] from committed gas species.
// Falls back to Earth dry-air c_p = 1004 J/(kg*K) when species masses are not populated.
[[nodiscard]] inline double computeAtmosphericMixtureSpecificHeatJoulesPerKilogramKelvin(
    const atmosphereState::PlanetAtmosphereState& atmosphere) noexcept {
    const double waterMass = std::max(0.0, atmosphere.atmosphericWaterVaporMassKilograms);
    const double carbonDioxideMass = std::max(0.0, atmosphere.atmosphericCarbonDioxideMassKilograms);
    const double nitrogenMass = std::max(0.0, atmosphere.atmosphericNitrogenMassKilograms);
    const double oxygenMass = std::max(0.0, atmosphere.atmosphericOxygenMassKilograms);
    const double silicateVaporMass = std::max(0.0, atmosphere.atmosphericSilicateVaporMassKilograms);
    const double totalMass = waterMass + carbonDioxideMass + nitrogenMass + oxygenMass + silicateVaporMass;
    if (!(totalMass > 0.0)) {
        return referenceDryAirSpecificHeatJoulesPerKilogramKelvin;
    }
    const double weightedHeatCapacity =
        waterMass * atmosphereState::waterVaporSpecificHeatJoulesPerKilogramKelvin +
        carbonDioxideMass * atmosphereState::carbonDioxideGasSpecificHeatJoulesPerKilogramKelvin +
        nitrogenMass * atmosphereState::nitrogenGasSpecificHeatJoulesPerKilogramKelvin +
        oxygenMass * atmosphereState::oxygenGasSpecificHeatJoulesPerKilogramKelvin +
        silicateVaporMass * atmosphereState::silicateVaporSpecificHeatJoulesPerKilogramKelvin;
    return std::max(weightedHeatCapacity / totalMass, 200.0);
}

// Single-source-of-truth tropospheric environmental lapse rate gamma [K/m] (Hartmann 2016; Pierrehumbert 2010;
// Robinson & Catling 2012; docs/credits.md):
//   gamma = min(0.0098, (g / c_p) * moistOrDryFactor * smoothstep(0.0, 2000.0, P_s))
// blending smoothly from dry (0.85) to wet (0.66) as ocean water covers the planet (~6.45 K/km on 1-bar wet Earth;
// exact 0.0 in vacuum).
[[nodiscard]] inline double evaluateAtmosphericEnvironmentalLapseRateKelvinPerMeter(
    double surfaceGravityMetersPerSecondSquared, double specificHeatJoulesPerKilogramKelvin,
    double surfacePressurePascals, double surfaceLiquidWaterAreaFraction) noexcept {
    if (!std::isfinite(surfaceGravityMetersPerSecondSquared) || !(surfaceGravityMetersPerSecondSquared > 0.0) ||
        !std::isfinite(specificHeatJoulesPerKilogramKelvin) || !(specificHeatJoulesPerKilogramKelvin > 0.0) ||
        !std::isfinite(surfacePressurePascals) || !(surfacePressurePascals > 0.0)) {
        return 0.0;
    }
    const double pressureActivation =
        math::evaluateSmoothStep(0.0, lapseRatePressureActivationUpperPascals, surfacePressurePascals);
    const double clampedWaterFraction =
        std::isfinite(surfaceLiquidWaterAreaFraction) ? std::clamp(surfaceLiquidWaterAreaFraction, 0.0, 1.0) : 0.0;
    const double wetBlend =
        math::evaluateSmoothStep(0.0, oceanWetnessLapseBlendUpperAreaFraction, clampedWaterFraction);
    const double moistOrDryFactor =
        dryEnvironmentalLapseFraction + wetBlend * (moistEnvironmentalLapseFraction - dryEnvironmentalLapseFraction);
    const double dryAdiabaticLapseRate = surfaceGravityMetersPerSecondSquared / specificHeatJoulesPerKilogramKelvin;
    return std::min(maximumEnvironmentalLapseRateKelvinPerMeter,
                    dryAdiabaticLapseRate * moistOrDryFactor * pressureActivation);
}

// Elevation-attenuated greenhouse blanketing factor G(z) >= 1.0 above sea level (Robinson & Catling 2012; Hartmann
// 2016):
//   G(z) = max(1.0, G_0 * exp(-4 * gamma * max(0, z) / max(T_ref, 50 K))).
[[nodiscard]] inline double evaluateLocalGreenhouseFactor(double baseGreenhouseFactor, double heightAboveSeaLevelMeters,
                                                          double lapseRateKelvinPerMeter,
                                                          double referenceTemperatureKelvin) noexcept {
    const double clampedBase = std::isfinite(baseGreenhouseFactor) ? std::max(baseGreenhouseFactor, 1.0) : 1.0;
    if (!(clampedBase > 1.0) || !std::isfinite(heightAboveSeaLevelMeters) || !(heightAboveSeaLevelMeters > 0.0) ||
        !std::isfinite(lapseRateKelvinPerMeter) || !(lapseRateKelvinPerMeter > 0.0)) {
        return clampedBase;
    }
    const double safeReferenceTemperature =
        std::isfinite(referenceTemperatureKelvin)
            ? std::max(referenceTemperatureKelvin, minimumReferenceTemperatureForLapseKelvin)
            : minimumReferenceTemperatureForLapseKelvin;
    const double exponent = (-4.0 * lapseRateKelvinPerMeter * heightAboveSeaLevelMeters) / safeReferenceTemperature;
    return std::max(1.0, clampedBase * std::exp(exponent));
}

// Equilibrium elevation lapse cooling Delta T_lapse [K] consistent with evaluateLocalGreenhouseFactor:
//   Delta T_lapse = T_ref * (1 - (G(z) / G_0)^(1/4))  (exact 0.0 when G_0 <= 1, z <= 0, or gamma <= 0).
[[nodiscard]] inline double evaluateElevationLapseCoolingKelvin(double baseGreenhouseFactor,
                                                                double heightAboveSeaLevelMeters,
                                                                double lapseRateKelvinPerMeter,
                                                                double referenceTemperatureKelvin) noexcept {
    if (!std::isfinite(baseGreenhouseFactor) || !(baseGreenhouseFactor > 1.0) ||
        !std::isfinite(heightAboveSeaLevelMeters) || !(heightAboveSeaLevelMeters > 0.0) ||
        !std::isfinite(lapseRateKelvinPerMeter) || !(lapseRateKelvinPerMeter > 0.0)) {
        return 0.0;
    }
    const double safeReferenceTemperature =
        std::isfinite(referenceTemperatureKelvin)
            ? std::max(referenceTemperatureKelvin, minimumReferenceTemperatureForLapseKelvin)
            : minimumReferenceTemperatureForLapseKelvin;
    const double localGreenhouseFactor = evaluateLocalGreenhouseFactor(
        baseGreenhouseFactor, heightAboveSeaLevelMeters, lapseRateKelvinPerMeter, safeReferenceTemperature);
    const double greenhouseRatio = std::clamp(localGreenhouseFactor / baseGreenhouseFactor, 0.0, 1.0);
    return safeReferenceTemperature * (1.0 - std::pow(greenhouseRatio, 0.25));
}

// Single-source-of-truth terrestrial snow/ice and glacier mass-balance equilibrium shared across column-hydrosphere
// drainage and column-climate snow-albedo forcing (Jennings et al. 2018 rain-snow transition; Hock 2003 degree-day
// melt).
[[nodiscard]] inline TerrestrialCryosphereEquilibrium evaluateTerrestrialCryosphereEquilibrium(
    double surfaceTemperatureKelvin, double grossPrecipitationMetersPerSecond,
    double potentialEvaporationMetersPerSecond) noexcept {
    TerrestrialCryosphereEquilibrium equilibrium{};
    if (!(grossPrecipitationMetersPerSecond > 0.0) ||
        surfaceTemperatureKelvin >= columnHydrosphere::cryosphereSnowfallTransitionUpperKelvin) {
        return equilibrium;
    }
    const double snowfallFraction =
        1.0 - math::evaluateSmoothStep(columnHydrosphere::cryosphereSnowfallTransitionLowerKelvin,
                                       columnHydrosphere::cryosphereSnowfallTransitionUpperKelvin,
                                       surfaceTemperatureKelvin);
    const double snowfallRate = grossPrecipitationMetersPerSecond * snowfallFraction;
    if (!(snowfallRate > 0.0)) {
        return equilibrium;
    }

    // Annual radiative/degree-day ablation (Hock 2003) + Clausius-Clapeyron sublimation + wind-scour floor.
    const double meltExcessKelvin =
        std::max(0.0, surfaceTemperatureKelvin - columnHydrosphere::cryosphereAnnualMeltOnsetKelvin);
    const double meltRate =
        columnHydrosphere::cryosphereDegreeDayMeltRateMetersPerSecondKelvin * meltExcessKelvin *
        math::evaluateSmoothStep(columnHydrosphere::cryosphereAnnualMeltRampLowerKelvin,
                                 columnHydrosphere::cryosphereAnnualMeltRampUpperKelvin, surfaceTemperatureKelvin);
    const double totalAblationRate = std::max(0.0, potentialEvaporationMetersPerSecond) + meltRate +
                                     columnHydrosphere::cryosphereMechanicalAblationFloorMetersPerSecond;
    const double massBalanceRatio = snowfallRate / totalAblationRate;

    const double warmSnowCutoff =
        1.0 - math::evaluateSmoothStep(columnHydrosphere::seaIceFreezingOnsetTemperatureKelvin,
                                       columnHydrosphere::cryosphereSnowfallTransitionUpperKelvin,
                                       surfaceTemperatureKelvin);
    const double snowFraction = std::clamp((massBalanceRatio / (massBalanceRatio + 0.50)) * warmSnowCutoff, 0.0, 1.0);
    const double coldGlacierFactor =
        1.0 - math::evaluateSmoothStep(columnHydrosphere::cryosphereGlacierFullCoverTemperatureKelvin,
                                       columnHydrosphere::seaIceFreezingOnsetTemperatureKelvin,
                                       surfaceTemperatureKelvin);
    const double firnSupplyFactor =
        snowfallRate / (snowfallRate + columnHydrosphere::cryosphereFirnSupplyScaleMetersPerSecond);
    const double rawGlacierFraction =
        math::evaluateSmoothStep(0.80, 3.50, massBalanceRatio) * coldGlacierFactor * firnSupplyFactor;
    const double glacierFraction = std::clamp(std::min(rawGlacierFraction, snowFraction), 0.0, 1.0);

    equilibrium.equilibriumSnowIceFraction = static_cast<float>(snowFraction);
    equilibrium.equilibriumGlacierFraction = static_cast<float>(glacierFraction);
    equilibrium.netSnowfallMassBalanceMetersPerSecond =
        equilibrium.equilibriumGlacierFraction > 0.0f ? std::max(0.0, snowfallRate - totalAblationRate) : 0.0;
    return equilibrium;
}

} // namespace derivean::simulation::columnClimate
