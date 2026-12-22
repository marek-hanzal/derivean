#pragma once

#include "column-aeolian/constant/ColumnAeolianConstants.hpp"
#include "column-aeolian/schema/PlanetaryAeolianRegime.hpp"
#include "column-thermal/fn/RadiativeEquilibrium.hpp"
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
    if (!(airDensityKilogramsPerCubicMeter > 0.0) || !(grainDiameterMeters > 0.0) ||
        !(surfaceGravityMetersPerSecondSquared > 0.0)) {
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

// Characteristic planetary boundary-layer wind friction velocity u_* [m/s] from solar-driven atmospheric heat-engine
// mechanical dissipation P_mech = rho_a * u_*^3 / sqrt(C_d) = eta_eff * F_surface_solar (Lorenz 1967; Peixoto & Oort
// 1992; Pierrehumbert 2010), accounting for thin-atmosphere radiative damping and dense-atmosphere solar attenuation.
[[nodiscard]] inline double computePlanetaryWindFrictionVelocityMetersPerSecond(
    double surfacePressurePascals, double airDensityKilogramsPerCubicMeter,
    double globalAbsorbedSolarFluxWattsPerSquareMeter, double atmosphericInfraredOpticalDepth) noexcept {
    if (!(surfacePressurePascals > 0.0) || !(airDensityKilogramsPerCubicMeter > 0.0) ||
        !(globalAbsorbedSolarFluxWattsPerSquareMeter > 0.0)) {
        return 0.0;
    }
    const double thinColumnEfficiency =
        surfacePressurePascals / (surfacePressurePascals + thinAtmosphereRadiativeDampingPressurePascals);
    // Optically thick atmospheres (Venus / dense Hadean steam) absorb/scatter most shortwave sunlight aloft, damping
    // deep surface boundary-layer wind speeds smoothly without inventing a hard pressure cutoff.
    const double surfaceShortwavePenetration = 1.0 / (1.0 + atmosphericShortwaveSurfaceWindAttenuationCoefficient *
                                                                std::max(atmosphericInfraredOpticalDepth, 0.0));
    const double surfaceMechanicalPowerWattsPerSquareMeter = planetaryWindMechanicalEfficiency * thinColumnEfficiency *
                                                             surfaceShortwavePenetration *
                                                             globalAbsorbedSolarFluxWattsPerSquareMeter;
    const double cubedFrictionVelocity =
        (surfaceMechanicalPowerWattsPerSquareMeter * std::sqrt(surfaceAerodynamicDragCoefficient)) /
        airDensityKilogramsPerCubicMeter;
    return std::clamp(std::cbrt(std::max(cubedFrictionVelocity, 0.0)), 0.0,
                      maximumCharacteristicWindFrictionVelocityMetersPerSecond);
}

// Kok et al. (2012) linear excess-stress saltation mass flux integrated analytically over a Rayleigh synoptic gust
// distribution with exact mean friction velocity u_* (scale s^2 = (4 / pi) * u_*^2):
//   <max(0, u^2 - u_*t^2)> = s^2 * exp(-u_*t^2 / s^2)
//   Q_salt = C_salt * (rho_a / g) * u_*t * s^2 * exp(-u_*t^2 / s^2)   [kg/(m*s)].
[[nodiscard]] inline double computeKokRayleighSaltationMassFluxKilogramsPerMeterSecond(
    double airDensityKilogramsPerCubicMeter, double surfaceGravityMetersPerSecondSquared,
    double characteristicWindFrictionVelocityMetersPerSecond,
    double thresholdFrictionVelocityMetersPerSecond) noexcept {
    if (!(airDensityKilogramsPerCubicMeter > 0.0) || !(surfaceGravityMetersPerSecondSquared > 0.0) ||
        !(characteristicWindFrictionVelocityMetersPerSecond > 0.0) ||
        !std::isfinite(thresholdFrictionVelocityMetersPerSecond) || !(thresholdFrictionVelocityMetersPerSecond > 0.0)) {
        return 0.0;
    }
    const double rayleighScaleSquared = (4.0 / std::numbers::pi) * characteristicWindFrictionVelocityMetersPerSecond *
                                        characteristicWindFrictionVelocityMetersPerSecond;
    const double thresholdRatioSquared =
        (thresholdFrictionVelocityMetersPerSecond * thresholdFrictionVelocityMetersPerSecond) / rayleighScaleSquared;
    if (thresholdRatioSquared >= 80.0) {
        return 0.0;
    }
    const double excessSpeedSquared = rayleighScaleSquared * std::exp(-thresholdRatioSquared);
    return kokSaltationMassFluxCoefficient * (airDensityKilogramsPerCubicMeter / surfaceGravityMetersPerSecondSquared) *
           thresholdFrictionVelocityMetersPerSecond * excessSpeedSquared;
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
    const double thresholdFrictionVelocity = computeShaoLuThresholdFrictionVelocityMetersPerSecond(
        optimalDiameter, referenceSilicateGrainDensityKilogramsPerCubicMeter, airDensity, gravity);

    const double solarConstant = columnThermal::solarConstantAtElapsedSeconds(
        columns.parameters.presentSolarConstantWattsPerSquareMeter, elapsedMidpointSeconds);
    const double bondAlbedo = std::clamp(columns.atmosphere.effectiveBondAlbedo, 0.0, 0.95);
    const double absorbedSolarFlux = 0.25 * (1.0 - bondAlbedo) * solarConstant;
    const double windFrictionVelocity =
        computePlanetaryWindFrictionVelocityMetersPerSecond(columns.atmosphere.surfacePressurePascals, airDensity,
                                                            absorbedSolarFlux, columns.atmosphere.infraredOpticalDepth);
    const double saltationFlux = computeKokRayleighSaltationMassFluxKilogramsPerMeterSecond(
        airDensity, gravity, windFrictionVelocity, thresholdFrictionVelocity);

    const double looseVolumetricDiffusivity = saltationFlux / referenceSilicateGrainDensityKilogramsPerCubicMeter;
    regime.surfaceAirDensityKilogramsPerCubicMeter = airDensity;
    regime.optimalGrainDiameterMeters = optimalDiameter;
    regime.thresholdFrictionVelocityMetersPerSecond = thresholdFrictionVelocity;
    regime.characteristicWindFrictionVelocityMetersPerSecond = windFrictionVelocity;
    regime.saltationMassFluxKilogramsPerMeterSecond = saltationFlux;
    regime.macroTopographicDiffusivitySquareMetersPerSecond =
        std::min(looseVolumetricDiffusivity * aeolianMacroReliefTransportEfficiency,
                 maximumAeolianMacroDiffusivitySquareMetersPerSecond);
    regime.craterAbrasionDiffusivitySquareMetersPerSecond =
        std::min(looseVolumetricDiffusivity * aeolianCraterAbrasionEfficiency,
                 maximumAeolianCraterDiffusivitySquareMetersPerSecond);
    return regime;
}

} // namespace derivean::simulation::columnAeolian
