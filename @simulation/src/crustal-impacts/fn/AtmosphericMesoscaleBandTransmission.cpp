#include "crustal-impacts/fn/EvaluateBolideAtmosphericEntry.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::simulation::crustalImpacts {

// Evaluates the analytical fraction in [0, 1] of nominal >= 1 km-crater impactors over DeRivean's authoritative
// broken power-law band [L_nom = 37.3 m, L_max = 30 km] (Brown et al. 2002 -2.70 below 100 m; Stuart & Binzel 2004 /
// Neukum et al. 2001 -2.08 above 100 m) that penetrate the atmosphere without airbursting or stalling below
// hypervelocity cratering speed, resolving intact (I_f >= 1) and fragmented (I_f < 1) sub-intervals separately across
// chondritic silicate (92%) and metallic iron (8%) populations.
// Exact vacuum invariance: returns 1.0 identically when surface air density <= 0.
double computeAtmosphericMesoscaleFluenceTransmission(double surfaceAirDensityKilogramsPerCubicMeter,
                                                      double atmosphericScaleHeightMeters,
                                                      double escapeVelocityMetersPerSecond,
                                                      double silicateDensityKilogramsPerCubicMeter,
                                                      double metallicDensityKilogramsPerCubicMeter) noexcept {
    if (!std::isfinite(surfaceAirDensityKilogramsPerCubicMeter) || !(surfaceAirDensityKilogramsPerCubicMeter > 0.0) ||
        !std::isfinite(atmosphericScaleHeightMeters) || !(atmosphericScaleHeightMeters > 0.0)) {
        return 1.0;
    }

    const double safeEscape = std::max(escapeVelocityMetersPerSecond, 0.0);
    const double nominalSpeed = std::sqrt(safeEscape * safeEscape + referenceBolideApproachSpeedMetersPerSecond *
                                                                        referenceBolideApproachSpeedMetersPerSecond);
    if (!(nominalSpeed > minimumCrateringSurfaceSpeedMetersPerSecond)) {
        return 0.0;
    }
    constexpr double medianEntryAngleRadians = 0.25 * std::numbers::pi;
    const double scaleHeight = std::max(atmosphericScaleHeightMeters, 100.0);
    const double silicateTransmission = computeSpeciesAtmosphericTransmissionOnProjectileRange(
        surfaceAirDensityKilogramsPerCubicMeter, scaleHeight, nominalSpeed, medianEntryAngleRadians,
        silicateDensityKilogramsPerCubicMeter, nominalOneKilometerCraterProjectileDiameterMeters,
        maximumExplicitBolideDiameterMeters);
    const double metallicTransmission = computeSpeciesAtmosphericTransmissionOnProjectileRange(
        surfaceAirDensityKilogramsPerCubicMeter, scaleHeight, nominalSpeed, medianEntryAngleRadians,
        metallicDensityKilogramsPerCubicMeter, nominalOneKilometerCraterProjectileDiameterMeters,
        maximumExplicitBolideDiameterMeters);
    return std::clamp((1.0 - metallicBolidePopulationFraction) * silicateTransmission +
                          metallicBolidePopulationFraction * metallicTransmission,
                      0.0, 1.0);
}

// Evaluates per-band atmospheric entry transmission in [0, 1] for each of the 5 mesoscale crater diameter bands
// ([4-30 km], [1.2-4 km], [400-1200 m], [130-400 m], [40-130 m]) by inverting each band's crater diameter limits
// into its exact Holsapple/Collins projectile diameter limits per impactor species.
// Ensures 40-130 m craters are 100% screened on 1-bar Earth & 90-bar Venus while 4-30 km craters keep their true
// unscreened flux without a 6.3x scalar-transmission undercount. Returns exact {1, 1, 1, 1, 1} in vacuum.
std::array<double, mesoscaleBandCount> computeAtmosphericMesoscaleBandFluenceTransmissions(
    double surfaceAirDensityKilogramsPerCubicMeter, double atmosphericScaleHeightMeters,
    double escapeVelocityMetersPerSecond, double surfaceGravityMetersPerSecondSquared,
    double targetDensityKilogramsPerCubicMeter, double silicateDensityKilogramsPerCubicMeter,
    double metallicDensityKilogramsPerCubicMeter) noexcept {
    std::array<double, mesoscaleBandCount> transmissions{};
    transmissions.fill(1.0);
    if (!std::isfinite(surfaceAirDensityKilogramsPerCubicMeter) || !(surfaceAirDensityKilogramsPerCubicMeter > 0.0) ||
        !std::isfinite(atmosphericScaleHeightMeters) || !(atmosphericScaleHeightMeters > 0.0)) {
        return transmissions;
    }

    const double safeEscape = std::max(escapeVelocityMetersPerSecond, 0.0);
    const double nominalSpeed = std::sqrt(safeEscape * safeEscape + referenceBolideApproachSpeedMetersPerSecond *
                                                                        referenceBolideApproachSpeedMetersPerSecond);
    if (!(nominalSpeed > minimumCrateringSurfaceSpeedMetersPerSecond)) {
        transmissions.fill(0.0);
        return transmissions;
    }
    constexpr double medianEntryAngleRadians = 0.25 * std::numbers::pi;
    const double sineAngle = std::sin(medianEntryAngleRadians);
    const double scaleHeight = std::max(atmosphericScaleHeightMeters, 100.0);
    const double safeTargetDensity = std::clamp(targetDensityKilogramsPerCubicMeter, 500.0, 10'000.0);

    for (std::uint32_t bandIndex = 0U; bandIndex < mesoscaleBandCount; ++bandIndex) {
        const double minimumCraterDiameter = mesoscaleBandMinimumDiameterMeters[bandIndex];
        const double maximumCraterDiameter = mesoscaleBandMaximumDiameterMeters[bandIndex];

        const double silicateMinimumProjectile = solveProjectileDiameterForCraterDiameterMeters(
            minimumCraterDiameter, silicateDensityKilogramsPerCubicMeter, safeTargetDensity,
            surfaceGravityMetersPerSecondSquared, nominalSpeed, sineAngle);
        const double silicateMaximumProjectile = solveProjectileDiameterForCraterDiameterMeters(
            maximumCraterDiameter, silicateDensityKilogramsPerCubicMeter, safeTargetDensity,
            surfaceGravityMetersPerSecondSquared, nominalSpeed, sineAngle);
        const double silicateTransmission = computeSpeciesAtmosphericTransmissionOnProjectileRange(
            surfaceAirDensityKilogramsPerCubicMeter, scaleHeight, nominalSpeed, medianEntryAngleRadians,
            silicateDensityKilogramsPerCubicMeter, silicateMinimumProjectile, silicateMaximumProjectile,
            minimumCraterDiameter, surfaceGravityMetersPerSecondSquared, safeTargetDensity);

        const double metallicMinimumProjectile = solveProjectileDiameterForCraterDiameterMeters(
            minimumCraterDiameter, metallicDensityKilogramsPerCubicMeter, safeTargetDensity,
            surfaceGravityMetersPerSecondSquared, nominalSpeed, sineAngle);
        const double metallicMaximumProjectile = solveProjectileDiameterForCraterDiameterMeters(
            maximumCraterDiameter, metallicDensityKilogramsPerCubicMeter, safeTargetDensity,
            surfaceGravityMetersPerSecondSquared, nominalSpeed, sineAngle);
        const double metallicTransmission = computeSpeciesAtmosphericTransmissionOnProjectileRange(
            surfaceAirDensityKilogramsPerCubicMeter, scaleHeight, nominalSpeed, medianEntryAngleRadians,
            metallicDensityKilogramsPerCubicMeter, metallicMinimumProjectile, metallicMaximumProjectile,
            minimumCraterDiameter, surfaceGravityMetersPerSecondSquared, safeTargetDensity);

        transmissions[bandIndex] = std::clamp((1.0 - metallicBolidePopulationFraction) * silicateTransmission +
                                                  metallicBolidePopulationFraction * metallicTransmission,
                                              0.0, 1.0);
    }
    return transmissions;
}

} // namespace derivean::simulation::crustalImpacts
