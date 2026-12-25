#pragma once

#include "column-aeolian/constant/ColumnAeolianConstants.hpp"
#include "column-aeolian/fn/EvaluateAeolianTransportPhysics.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::columnAeolian {

// Steady-state topsoil gravimetric moisture content [%] derived continuously from Budyko (1974) aridity index and
// local gross precipitation [m/s]. Returns exact 0.0 when grossPrecipitationMetersPerSecond <= 0 (dry planets).
[[nodiscard]] inline double computeTopsoilGravimetricMoisturePercent(
    double budykoAridityIndex, double grossPrecipitationMetersPerSecond) noexcept {
    if (!std::isfinite(grossPrecipitationMetersPerSecond) || !(grossPrecipitationMetersPerSecond > 0.0)) {
        return 0.0;
    }
    const double clampedAridity = std::isfinite(budykoAridityIndex) ? std::max(budykoAridityIndex, 0.0) : 0.0;
    const double aridityRatio = clampedAridity / topsoilWetnessHalfAridityIndex;
    const double aridityWetness = 1.0 / (1.0 + aridityRatio * aridityRatio);
    const double precipitationSupply =
        grossPrecipitationMetersPerSecond /
        (grossPrecipitationMetersPerSecond + topsoilWettingPrecipitationScaleMetersPerSecond);
    return topsoilFieldCapacityMoisturePercent * aridityWetness * precipitationSupply;
}

// Fecan, Marticorena & Bergametti (1999) Ann. Geophys. 17:149-157 Eq. 15 dimensionless wet-to-dry saltation threshold
// multiplier sqrt(1 + 1.21 * (w - w')^0.68) for gravimetric soil moisture w > w' (both in percent), else exact 1.0.
[[nodiscard]] inline double computeFecanMoistureThresholdMultiplier(
    double gravimetricSoilMoisturePercent,
    double thresholdSoilMoisturePercent = fecanSilicateSandThresholdMoisturePercent) noexcept {
    if (!std::isfinite(gravimetricSoilMoisturePercent) ||
        !(gravimetricSoilMoisturePercent > thresholdSoilMoisturePercent)) {
        return 1.0;
    }
    const double excessMoisturePercent = gravimetricSoilMoisturePercent - thresholdSoilMoisturePercent;
    return std::sqrt(1.0 +
                     fecanMoistureCohesionCoefficient * std::pow(excessMoisturePercent, fecanMoistureCohesionExponent));
}

// Kok et al. (2012) Eq. 2.21 Rayleigh-gust saltation mass flux [kg/(m*s)] incorporating Fecan et al. (1999) capillary
// moisture cohesion: airborne hop momentum remains governed by dry impact threshold u_*it_dry while interparticle
// liquid bridges monotonically raise the bed detachment threshold toward wet fluid threshold u_*ft_wet (reducing to
// exact dry Kok saltation flux whenever fecanMoistureThresholdMultiplier <= 1.0).
[[nodiscard]] inline double computeMoistureInhibitedKokSaltationMassFluxKilogramsPerMeterSecond(
    double airDensityKilogramsPerCubicMeter, double surfaceGravityMetersPerSecondSquared,
    double characteristicWindFrictionVelocityMetersPerSecond, double dryImpactThresholdFrictionVelocityMetersPerSecond,
    double fecanMoistureThresholdMultiplier) noexcept {
    const double dryFlux = computeKokRayleighSaltationMassFluxKilogramsPerMeterSecond(
        airDensityKilogramsPerCubicMeter, surfaceGravityMetersPerSecondSquared,
        characteristicWindFrictionVelocityMetersPerSecond, dryImpactThresholdFrictionVelocityMetersPerSecond);
    if (!(dryFlux > 0.0) || !std::isfinite(fecanMoistureThresholdMultiplier) ||
        !(fecanMoistureThresholdMultiplier > 1.0)) {
        return dryFlux;
    }
    const double multiplierSquared = fecanMoistureThresholdMultiplier * fecanMoistureThresholdMultiplier;
    const double wetToDryThresholdRatio =
        fecanMoistureThresholdMultiplier *
        (1.0 + ((1.0 / kokImpactToFluidThresholdRatio) - 1.0) * (1.0 - 1.0 / multiplierSquared));
    const double rayleighScaleSquared = (4.0 / std::numbers::pi) * characteristicWindFrictionVelocityMetersPerSecond *
                                        characteristicWindFrictionVelocityMetersPerSecond;
    const double dryThresholdSquared =
        dryImpactThresholdFrictionVelocityMetersPerSecond * dryImpactThresholdFrictionVelocityMetersPerSecond;
    const double wetThresholdSquared = dryThresholdSquared * wetToDryThresholdRatio * wetToDryThresholdRatio;
    const double exponentDelta = (wetThresholdSquared - dryThresholdSquared) / rayleighScaleSquared;
    if (!std::isfinite(exponentDelta) || exponentDelta >= 80.0) {
        return 0.0;
    }
    return dryFlux * std::exp(-exponentDelta);
}

// Andreotti, Claudin & Douady (2002) & Claudin & Andreotti (2006) aerodynamic drag length L_drag = (rho_p / rho_a) * d
// [m] setting the planetary elementary dune wavelength scale (lambda_dune ~ 53 * L_drag). Returns 0.0 in vacuum.
[[nodiscard]] inline double computeAerodynamicDragLengthMeters(double particleDensityKilogramsPerCubicMeter,
                                                               double airDensityKilogramsPerCubicMeter,
                                                               double grainDiameterMeters) noexcept {
    if (!std::isfinite(particleDensityKilogramsPerCubicMeter) || !(particleDensityKilogramsPerCubicMeter > 0.0) ||
        !std::isfinite(airDensityKilogramsPerCubicMeter) || !(airDensityKilogramsPerCubicMeter > 0.0) ||
        !std::isfinite(grainDiameterMeters) || !(grainDiameterMeters > 0.0)) {
        return 0.0;
    }
    return (particleDensityKilogramsPerCubicMeter / airDensityKilogramsPerCubicMeter) * grainDiameterMeters;
}

// Raupach, Gillette & Leys (1993) & Okin (2008) C^1 strictly decreasing vegetation shear-stress partitioning ratio
// R_vegetation(leafAreaIndex) in [0.08, 1.0]. Returns exact 1.0 for barren deserts (leafAreaIndex <= 0) and stays
// strictly finite and positive even for closed canopy forests (lambda >= 2.0).
[[nodiscard]] inline double evaluateAeolianVegetationStressRatio(double leafAreaIndex) noexcept {
    if (!std::isfinite(leafAreaIndex) || !(leafAreaIndex > 0.0)) {
        return 1.0;
    }
    const double roughnessDensity = aeolianVegetationFrontalAreaPerLeafAreaIndex * leafAreaIndex;
    constexpr double basalShieldingFactor = raupachSpatialStressUniformityParameter * raupachBasalToFrontalAreaRatio;
    constexpr double frontalDragFactor = raupachSpatialStressUniformityParameter * raupachElementToSurfaceDragRatio;
    if (roughnessDensity <= raupachOkinTransitionRoughnessDensity) {
        const double denominator =
            (1.0 - basalShieldingFactor * roughnessDensity) * (1.0 + frontalDragFactor * roughnessDensity);
        return std::clamp(1.0 / std::sqrt(denominator), minimumAeolianVegetationStressRatio, 1.0);
    }
    constexpr double transitionRoughness = raupachOkinTransitionRoughnessDensity;
    constexpr double transitionDenominator =
        (1.0 - basalShieldingFactor * transitionRoughness) * (1.0 + frontalDragFactor * transitionRoughness);
    constexpr double transitionDenominatorSlope = (frontalDragFactor - basalShieldingFactor) -
                                                  2.0 * basalShieldingFactor * frontalDragFactor * transitionRoughness;
    const double transitionSquareRoot = std::sqrt(transitionDenominator);
    const double transitionStressRatio = 1.0 / transitionSquareRoot;
    const double transitionNegativeSlope =
        (0.5 * transitionDenominatorSlope) / (transitionDenominator * transitionSquareRoot);
    const double tailSpan = std::max(transitionStressRatio - minimumAeolianVegetationStressRatio, 1.0e-12);
    const double exponentialDecayRate = transitionNegativeSlope / tailSpan;
    const double excessRoughness = roughnessDensity - transitionRoughness;
    return minimumAeolianVegetationStressRatio +
           tailSpan * std::exp(-std::min(exponentialDecayRate * excessRoughness, 80.0));
}

} // namespace derivean::simulation::columnAeolian
