#include "crustal-impacts/fn/EvaluateBolideAtmosphericEntry.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::crustalImpacts {

// Evaluates Chyba, Thomas & Zahnle (1993) / Hills & Goda (1993) / Collins, Melosh & Marcus (2005, Eqs. 7-18)
// atmospheric aerodynamic deceleration, stagnation ram-pressure fragmentation (rho(z_*) * v^2 = Y_i), pancake lateral
// dispersion to f_p = 7 L_0, and exact airburst vs. decelerated surface impact kinetic-energy partitioning.
// Exact vacuum invariance: returns unmodified pre-entry speed and zero atmospheric heating when air density <= 0.
BolideAtmosphericEntryResult evaluateBolideAtmosphericEntry(const PhysicalBolideImpactEvent& bolide,
                                                            double surfaceAirDensityKilogramsPerCubicMeter,
                                                            double atmosphericScaleHeightMeters) noexcept {
    BolideAtmosphericEntryResult result{};
    if (!(bolide.projectileMassKilograms > 0.0) || !(bolide.projectileDensityKilogramsPerCubicMeter > 0.0) ||
        !(bolide.impactSpeedMetersPerSecond > 0.0)) {
        return result;
    }

    const double incomingSpeed = bolide.impactSpeedMetersPerSecond;
    const double incomingKineticEnergy = bolide.kineticEnergyJoules > 0.0
                                             ? bolide.kineticEnergyJoules
                                             : (0.5 * bolide.projectileMassKilograms * incomingSpeed * incomingSpeed);
    result.surfaceImpactSpeedMetersPerSecond = incomingSpeed;
    result.surfaceDeliveredKineticEnergyJoules = incomingKineticEnergy;
    result.atmosphericHeatingEnergyJoules = 0.0;

    if (!std::isfinite(surfaceAirDensityKilogramsPerCubicMeter) || !(surfaceAirDensityKilogramsPerCubicMeter > 0.0) ||
        !std::isfinite(atmosphericScaleHeightMeters) || !(atmosphericScaleHeightMeters > 0.0)) {
        return result;
    }

    result.enteredAtmosphere = true;
    const double projectileDensity = bolide.projectileDensityKilogramsPerCubicMeter;
    const double projectileVolume = bolide.projectileMassKilograms / projectileDensity;
    const double projectileDiameter = std::cbrt((6.0 * projectileVolume) / std::numbers::pi);
    const double sineAngle = std::clamp(std::sin(bolide.impactAngleRadians), 1.0e-3, 1.0);
    const double scaleHeight = std::max(atmosphericScaleHeightMeters, 100.0);
    const double yieldStrength = computeBolideYieldStrengthPascals(projectileDensity);
    result.impactorYieldStrengthPascals = yieldStrength;

    // Pre-breakup exponential drag parameter a = 3 * C_D * H / (2 * rho_i * L_0 * sin(theta)) so that:
    //   v_intact(z) = v_0 * exp(-0.5 * a * rho(z)),   q(z) = rho(z) * v_intact(z)^2 = rho(z) * v_0^2 * exp(-a *
    //   rho(z)).
    const double dragDensityScale =
        (1.5 * bolideAtmosphericDragCoefficient * scaleHeight) / (projectileDensity * projectileDiameter * sineAngle);
    const double incomingSpeedSquared = incomingSpeed * incomingSpeed;
    const double breakupParameter = (std::numbers::e * dragDensityScale * yieldStrength) / incomingSpeedSquared;
    result.breakupParameter = breakupParameter;

    double surfaceSpeed =
        incomingSpeed * std::exp(-std::min(0.5 * dragDensityScale * surfaceAirDensityKilogramsPerCubicMeter, 700.0));
    if (breakupParameter < 1.0) {
        const double breakupProduct = solveAscendingLambertBreakupProduct(breakupParameter);
        const double breakupAirDensity = (yieldStrength / incomingSpeedSquared) * std::exp(breakupProduct);
        if (breakupAirDensity < surfaceAirDensityKilogramsPerCubicMeter) {
            result.fragmented = true;
            const double breakupAltitude =
                scaleHeight * std::log(surfaceAirDensityKilogramsPerCubicMeter / breakupAirDensity);
            const double breakupSpeed = incomingSpeed * std::exp(-0.5 * breakupProduct);
            const double dispersionLength =
                projectileDiameter * sineAngle *
                std::sqrt(projectileDensity / (bolideAtmosphericDragCoefficient * breakupAirDensity));
            const double pancakeSpreadRoot =
                std::sqrt(bolidePancakeDisruptionFactor * bolidePancakeDisruptionFactor - 1.0);
            const double airburstAltitude =
                breakupAltitude -
                2.0 * scaleHeight * std::log1p((dispersionLength / (2.0 * scaleHeight)) * pancakeSpreadRoot);

            result.breakupAltitudeMeters = breakupAltitude;
            result.dispersionLengthMeters = dispersionLength;
            result.airburstAltitudeMeters = airburstAltitude;

            const double completeAirburstAltitudeMeters = airburstCompleteTransitionScaleHeightFraction * scaleHeight;
            if (airburstAltitude >= completeAirburstAltitudeMeters) {
                result.airburstOccurred = true;
                result.surfaceImpactSpeedMetersPerSecond = 0.0;
                result.surfaceDeliveredKineticEnergyJoules = 0.0;
                result.atmosphericHeatingEnergyJoules = incomingKineticEnergy;
                return result;
            }

            // Fragmented debris pancake reaches ground before reaching f_p * L_0 (z_b <= 0) or transitions smoothly
            // through a grazing near-ground burst (0 < z_b < 0.25 * H): integrate exact spreading drag from z_* down
            // to max(0, z_b) using cancellation-free expm1, then apply expanded-pancake (f_p^2) drag over [0, z_b]
            // and a C^1 taper to 0 at 0.25 * H so there is zero kinetic-energy cliff across z_b == 0.
            const double spreadingEndAltitudeMeters = std::max(0.0, airburstAltitude);
            const double halfScaleDescent =
                std::min(std::max(0.0, breakupAltitude - spreadingEndAltitudeMeters) / (2.0 * scaleHeight), 30.0);
            const double deltaAlpha = std::expm1(halfScaleDescent);
            const double alpha = 1.0 + deltaAlpha;
            const double aspectRatio = (2.0 * scaleHeight) / std::max(dispersionLength, 1.0e-6);
            const double spreadingIntegralMeters =
                scaleHeight * (deltaAlpha * (alpha + 1.0) + (1.0 / 6.0) * aspectRatio * aspectRatio * deltaAlpha *
                                                                deltaAlpha * deltaAlpha * (3.0 * alpha + 1.0));
            const double postBreakupExponent =
                (0.75 * bolideAtmosphericDragCoefficient * breakupAirDensity * spreadingIntegralMeters) /
                (projectileDensity * projectileDiameter * sineAngle);
            surfaceSpeed = breakupSpeed * std::exp(-std::min(postBreakupExponent, 700.0));
            if (airburstAltitude > 0.0) {
                const double expandedCrossSectionFactor = bolidePancakeDisruptionFactor * bolidePancakeDisruptionFactor;
                const double remainingColumnIntegralMeters =
                    scaleHeight * (-std::expm1(-std::min(airburstAltitude / scaleHeight, 700.0)));
                const double postBurstDragExponent =
                    (0.75 * bolideAtmosphericDragCoefficient * expandedCrossSectionFactor *
                     surfaceAirDensityKilogramsPerCubicMeter * remainingColumnIntegralMeters) /
                    (projectileDensity * projectileDiameter * sineAngle);
                const double airburstTransitionBlend =
                    evaluateCubicSmoothstep(0.0, completeAirburstAltitudeMeters, airburstAltitude);
                surfaceSpeed *= std::exp(-std::min(postBurstDragExponent, 700.0)) * (1.0 - airburstTransitionBlend);
            }
        }
    }

    const double speedRatio = std::clamp(surfaceSpeed / incomingSpeed, 0.0, 1.0);
    const double surfaceKineticEnergy = incomingKineticEnergy * (speedRatio * speedRatio);
    result.surfaceImpactSpeedMetersPerSecond = surfaceSpeed;
    result.surfaceDeliveredKineticEnergyJoules = surfaceKineticEnergy;
    result.atmosphericHeatingEnergyJoules = std::max(0.0, incomingKineticEnergy - surfaceKineticEnergy);
    return result;
}

} // namespace derivean::simulation::crustalImpacts
