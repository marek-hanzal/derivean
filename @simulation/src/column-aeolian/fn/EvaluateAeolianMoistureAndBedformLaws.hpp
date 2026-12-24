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
// [m] setting the planetary elementary dune wavelength scale (lambda_dune ~ 20 * L_drag). Returns 0.0 in vacuum.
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

} // namespace derivean::simulation::columnAeolian
