#pragma once

#include "astronomy/solar/fn/EvaluateGoughSolarConstant.hpp"
#include "column-aeolian/constant/ColumnAeolianConstants.hpp"
#include "column-aeolian/schema/PlanetaryAeolianRegime.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

namespace derivean::simulation::columnAeolian {

// Ideal-gas atmospheric surface density rho_a = P_s * M_bar / (R * T_s) [kg/m^3]. Returns 0.0 in vacuum.
[[nodiscard]] inline double computeAtmosphericSurfaceDensityKilogramsPerCubicMeter(
    double surfacePressurePascals, double meanMolarMassKilogramsPerMole, double surfaceTemperatureKelvin) noexcept {
    if (!std::isfinite(surfacePressurePascals) || !(surfacePressurePascals > 0.0) ||
        !std::isfinite(meanMolarMassKilogramsPerMole) || !(meanMolarMassKilogramsPerMole > 0.0) ||
        !std::isfinite(surfaceTemperatureKelvin) || !(surfaceTemperatureKelvin > 0.0)) {
        return 0.0;
    }
    return (surfacePressurePascals * meanMolarMassKilogramsPerMole) /
           (material::universalGasConstantJoulesPerMoleKelvin * surfaceTemperatureKelvin);
}

// Analytical minimum-threshold grain diameter d_opt = sqrt(gamma / ((rho_p - rho_a) * g)) [m] minimizing Shao & Lu
// (2000) fluid threshold friction velocity (~105 um on Earth, ~171 um on Mars, ~112 um on Venus).
[[nodiscard]] inline double computeShaoLuOptimalGrainDiameterMeters(
    double particleDensityKilogramsPerCubicMeter, double airDensityKilogramsPerCubicMeter,
    double surfaceGravityMetersPerSecondSquared) noexcept {
    const double buoyancyDensity =
        std::max(particleDensityKilogramsPerCubicMeter - airDensityKilogramsPerCubicMeter, 100.0);
    const double safeGravity = std::max(surfaceGravityMetersPerSecondSquared, 0.1);
    return std::sqrt(shaoLuInterparticleCohesionKilogramsPerSecondSquared / (buoyancyDensity * safeGravity));
}

// Shao & Lu (2000) Eq. 24 fluid saltation threshold friction velocity u_*ft(d) [m/s] accounting for gravity and
// interparticle van der Waals cohesion. Returns +infinity in exact vacuum (air density <= 0).
[[nodiscard]] inline double computeShaoLuThresholdFrictionVelocityMetersPerSecond(
    double grainDiameterMeters, double particleDensityKilogramsPerCubicMeter, double airDensityKilogramsPerCubicMeter,
    double surfaceGravityMetersPerSecondSquared) noexcept {
    if (!std::isfinite(airDensityKilogramsPerCubicMeter) || !(airDensityKilogramsPerCubicMeter > 0.0) ||
        !std::isfinite(grainDiameterMeters) || !(grainDiameterMeters > 0.0) ||
        !std::isfinite(surfaceGravityMetersPerSecondSquared) || !(surfaceGravityMetersPerSecondSquared > 0.0)) {
        return std::numeric_limits<double>::infinity();
    }
    const double buoyancyDensity =
        std::max(particleDensityKilogramsPerCubicMeter - airDensityKilogramsPerCubicMeter, 100.0);
    const double gravityTerm = (buoyancyDensity / airDensityKilogramsPerCubicMeter) *
                               surfaceGravityMetersPerSecondSquared * grainDiameterMeters;
    const double cohesionTerm =
        shaoLuInterparticleCohesionKilogramsPerSecondSquared / (airDensityKilogramsPerCubicMeter * grainDiameterMeters);
    return std::sqrt(shaoLuFluidThresholdCoefficient * (gravityTerm + cohesionTerm));
}

// Bagnold (1941) / Kok et al. (2012) §2.3.2 impact saltation threshold friction velocity u_*it = 0.80 * u_*ft [m/s]
// governing sustained splash-driven saltation flux. Returns +infinity in vacuum.
[[nodiscard]] inline double computeKokImpactThresholdFrictionVelocityMetersPerSecond(
    double fluidThresholdFrictionVelocityMetersPerSecond) noexcept {
    if (!std::isfinite(fluidThresholdFrictionVelocityMetersPerSecond) ||
        !(fluidThresholdFrictionVelocityMetersPerSecond > 0.0)) {
        return std::numeric_limits<double>::infinity();
    }
    return kokImpactToFluidThresholdRatio * fluidThresholdFrictionVelocityMetersPerSecond;
}

// Characteristic planetary boundary-layer wind friction velocity u_* [m/s] from solar-driven atmospheric heat-engine
// mechanical dissipation P_mech = rho_a * u_*^3 / sqrt(C_d) = eta_eff * F_surface_solar (Lorenz 1967; Peixoto & Oort
// 1992; Pierrehumbert 2010), incorporating:
//   1. Quadratic thin-atmosphere radiative damping & surface-air coupling (P / (P + P_0))^2 so u_* ~ P^(1/3) -> 0
//      continuously as P -> 0+ with zero vacuum-limit step discontinuity.
//   2. Smooth baroclinic thermal-wind enthalpy scaling from ideal-gas c_iso^2 = P / rho_a = R * T_s / M_bar
//      (exact 1.0 at Earth reference 288 K air, smoothly saturating toward 2.0 in hot atmospheres) so wind stress
//      and saltation decrease monotonically in colder atmospheres rather than growing inversely with air density.
//   3. Smooth shortwave attenuation under optically thick cloud/greenhouse decks.
[[nodiscard]] inline double computePlanetaryWindFrictionVelocityMetersPerSecond(
    double surfacePressurePascals, double airDensityKilogramsPerCubicMeter,
    double globalAbsorbedSolarFluxWattsPerSquareMeter, double atmosphericInfraredOpticalDepth) noexcept {
    if (!std::isfinite(surfacePressurePascals) || !(surfacePressurePascals > 0.0) ||
        !std::isfinite(airDensityKilogramsPerCubicMeter) || !(airDensityKilogramsPerCubicMeter > 0.0) ||
        !std::isfinite(globalAbsorbedSolarFluxWattsPerSquareMeter) ||
        !(globalAbsorbedSolarFluxWattsPerSquareMeter > 0.0)) {
        return 0.0;
    }
    const double pressureRatio =
        surfacePressurePascals / (surfacePressurePascals + thinAtmosphereRadiativeDampingPressurePascals);
    const double thinColumnEfficiency = pressureRatio * pressureRatio;
    const double safeOpticalDepth =
        std::isfinite(atmosphericInfraredOpticalDepth) ? std::max(atmosphericInfraredOpticalDepth, 0.0) : 0.0;
    const double surfaceShortwavePenetration =
        1.0 / (1.0 + atmosphericShortwaveSurfaceWindAttenuationCoefficient * safeOpticalDepth);
    const double isothermalSoundSpeedSquared = surfacePressurePascals / airDensityKilogramsPerCubicMeter;
    const double thermalScaleRatio =
        isothermalSoundSpeedSquared / referenceEarthIsothermalSoundSpeedSquaredMetersSquaredPerSecondSquared;
    double baroclinicThermalCoupling = 0.0;
    if (!std::isfinite(thermalScaleRatio) || thermalScaleRatio > 1.0e12) {
        baroclinicThermalCoupling = 2.0;
    } else if (thermalScaleRatio > 1.0) {
        baroclinicThermalCoupling = 2.0 / (1.0 + 1.0 / thermalScaleRatio);
    } else if (thermalScaleRatio > 0.0) {
        baroclinicThermalCoupling = (2.0 * thermalScaleRatio) / (1.0 + thermalScaleRatio);
    }
    const double surfaceMechanicalPowerWattsPerSquareMeter = planetaryWindMechanicalEfficiency * thinColumnEfficiency *
                                                             surfaceShortwavePenetration * baroclinicThermalCoupling *
                                                             globalAbsorbedSolarFluxWattsPerSquareMeter;
    const double cubedFrictionVelocity =
        (surfaceMechanicalPowerWattsPerSquareMeter * std::sqrt(surfaceAerodynamicDragCoefficient)) /
        airDensityKilogramsPerCubicMeter;
    if (!std::isfinite(cubedFrictionVelocity) || !(cubedFrictionVelocity > 0.0)) {
        return 0.0;
    }
    return std::clamp(std::cbrt(cubedFrictionVelocity), 0.0, maximumCharacteristicWindFrictionVelocityMetersPerSecond);
}

// Kok et al. (2012) Eq. 2.21 linear excess-stress saltation mass flux integrated analytically over a Rayleigh synoptic
// gust distribution with exact mean friction velocity u_* (scale s^2 = (4 / pi) * u_*^2) above the impact threshold
// u_*it:
//   <max(0, u^2 - u_*it^2)> = s^2 * exp(-u_*it^2 / s^2)
//   Q_salt = C_salt * (rho_a / g) * u_*it * s^2 * exp(-u_*it^2 / s^2)   [kg/(m*s)].
[[nodiscard]] inline double computeKokRayleighSaltationMassFluxKilogramsPerMeterSecond(
    double airDensityKilogramsPerCubicMeter, double surfaceGravityMetersPerSecondSquared,
    double characteristicWindFrictionVelocityMetersPerSecond,
    double impactThresholdFrictionVelocityMetersPerSecond) noexcept {
    if (!std::isfinite(airDensityKilogramsPerCubicMeter) || !(airDensityKilogramsPerCubicMeter > 0.0) ||
        !std::isfinite(surfaceGravityMetersPerSecondSquared) || !(surfaceGravityMetersPerSecondSquared > 0.0) ||
        !std::isfinite(characteristicWindFrictionVelocityMetersPerSecond) ||
        !(characteristicWindFrictionVelocityMetersPerSecond > 0.0) ||
        !std::isfinite(impactThresholdFrictionVelocityMetersPerSecond) ||
        !(impactThresholdFrictionVelocityMetersPerSecond > 0.0)) {
        return 0.0;
    }
    const double rayleighScaleSquared = (4.0 / std::numbers::pi) * characteristicWindFrictionVelocityMetersPerSecond *
                                        characteristicWindFrictionVelocityMetersPerSecond;
    const double thresholdRatioSquared =
        (impactThresholdFrictionVelocityMetersPerSecond * impactThresholdFrictionVelocityMetersPerSecond) /
        rayleighScaleSquared;
    if (!std::isfinite(thresholdRatioSquared) || thresholdRatioSquared >= 80.0) {
        return 0.0;
    }
    const double excessSpeedSquared = rayleighScaleSquared * std::exp(-thresholdRatioSquared);
    return kokSaltationMassFluxCoefficient * (airDensityKilogramsPerCubicMeter / surfaceGravityMetersPerSecondSquared) *
           impactThresholdFrictionVelocityMetersPerSecond * excessSpeedSquared;
}

[[nodiscard]] inline PlanetaryAeolianRegime evaluatePlanetaryAeolianRegime(
    const planetColumns::PlanetColumns& columns, double elapsedMidpointSeconds,
    double meanSurfaceTemperatureKelvin) noexcept {
    PlanetaryAeolianRegime regime{};
    if (!columns.parameters.enableAtmosphere || !(columns.atmosphere.surfacePressurePascals > 0.0)) {
        return regime;
    }

    const double gravity = std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.1);
    const double airDensity = computeAtmosphericSurfaceDensityKilogramsPerCubicMeter(
        columns.atmosphere.surfacePressurePascals, columns.atmosphere.meanMolarMassKilogramsPerMole,
        std::max(meanSurfaceTemperatureKelvin, 10.0));
    if (!(airDensity > 0.0)) {
        return regime;
    }

    const double optimalDiameter = computeShaoLuOptimalGrainDiameterMeters(
        referenceSilicateGrainDensityKilogramsPerCubicMeter, airDensity, gravity);
    const double fluidThresholdFrictionVelocity = computeShaoLuThresholdFrictionVelocityMetersPerSecond(
        optimalDiameter, referenceSilicateGrainDensityKilogramsPerCubicMeter, airDensity, gravity);
    const double impactThresholdFrictionVelocity =
        computeKokImpactThresholdFrictionVelocityMetersPerSecond(fluidThresholdFrictionVelocity);

    const double solarConstant = astronomy::evaluateGoughSolarConstantAtElapsedSeconds(
        columns.parameters.presentSolarConstantWattsPerSquareMeter, elapsedMidpointSeconds);
    const double bondAlbedo = std::clamp(columns.atmosphere.effectiveBondAlbedo, 0.0, 0.95);
    const double absorbedSolarFlux = 0.25 * (1.0 - bondAlbedo) * solarConstant;
    const double windFrictionVelocity =
        computePlanetaryWindFrictionVelocityMetersPerSecond(columns.atmosphere.surfacePressurePascals, airDensity,
                                                            absorbedSolarFlux, columns.atmosphere.infraredOpticalDepth);
    const double saltationFlux = computeKokRayleighSaltationMassFluxKilogramsPerMeterSecond(
        airDensity, gravity, windFrictionVelocity, impactThresholdFrictionVelocity);

    const double looseVolumetricDiffusivity = saltationFlux / referenceSilicateGrainDensityKilogramsPerCubicMeter;
    regime.surfaceAirDensityKilogramsPerCubicMeter = airDensity;
    regime.optimalGrainDiameterMeters = optimalDiameter;
    regime.thresholdFrictionVelocityMetersPerSecond = fluidThresholdFrictionVelocity;
    regime.impactThresholdFrictionVelocityMetersPerSecond = impactThresholdFrictionVelocity;
    regime.characteristicWindFrictionVelocityMetersPerSecond = windFrictionVelocity;
    regime.saltationMassFluxKilogramsPerMeterSecond = saltationFlux;
    regime.craterAbrasionDiffusivitySquareMetersPerSecond =
        std::min(looseVolumetricDiffusivity * aeolianCraterAbrasionEfficiency,
                 maximumAeolianCraterDiffusivitySquareMetersPerSecond);
    regime.macroTopographicDiffusivitySquareMetersPerSecond =
        std::min(looseVolumetricDiffusivity * aeolianMacroReliefTransportEfficiency,
                 maximumAeolianMacroDiffusivitySquareMetersPerSecond);
    return regime;
}

} // namespace derivean::simulation::columnAeolian
