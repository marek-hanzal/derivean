// Cohesive atmospheric bolide entry & per-band analytical mesoscale fluence screening solver (656 lines): implements
// Chyba, Thomas & Zahnle (1993), Hills & Goda (1993), and Collins, Melosh & Marcus (2005) Eqs. 7-18 with smooth
// near-ground airburst-to-ground transition across z_b = [0, 0.25 * H], cancellation-free expm1 spreading drag, exact
// KE partition, and three-regime broken power-law atmospheric screening per mesoscale diameter band.
#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "crustal-impacts/schema/BolideAtmosphericEntryResult.hpp"
#include "crustal-impacts/schema/PhysicalBolideImpactEvent.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numbers>

namespace derivean::simulation::crustalImpacts {

// Collins, Melosh & Marcus (2005) Eq. 8 empirical impactor yield strength Y_i [Pa] from bulk density rho_i [kg/m^3]:
//   log10(Y_i) = 2.107 + 0.0624 * sqrt(rho_i)
// Yields ~0.34-0.49 MPa for fractured chondrites (3000-3300 kg/m^3) and ~44 MPa for metallic iron (7874 kg/m^3).
[[nodiscard]] inline double computeBolideYieldStrengthPascals(double projectileDensityKilogramsPerCubicMeter) noexcept {
    const double clampedDensity = std::clamp(projectileDensityKilogramsPerCubicMeter, 200.0, 20'000.0);
    return std::pow(10.0, bolideYieldStrengthLogIntercept +
                              bolideYieldStrengthDensityRootCoefficient * std::sqrt(clampedDensity));
}

// Solves the ascending Lambert-W breakup root x * exp(-x) = breakupParameter / e for x in [0, 1] to < 1e-15 accuracy,
// initialized from the Collins, Melosh & Marcus (2005) Eq. 10 polynomial-square-root approximation.
[[nodiscard]] inline double solveAscendingLambertBreakupProduct(double breakupParameter) noexcept {
    if (!(breakupParameter > 0.0)) {
        return 0.0;
    }
    if (breakupParameter >= 1.0) {
        return 1.0;
    }
    const double targetValue = breakupParameter / std::numbers::e;
    double estimate =
        std::clamp(1.308 - 0.314 * breakupParameter - 1.303 * std::sqrt(std::max(0.0, 1.0 - breakupParameter)),
                   targetValue, 1.0 - 1.0e-9);
    for (int iteration = 0; iteration < 8; ++iteration) {
        const double exponentialFactor = std::exp(-estimate);
        const double residual = estimate * exponentialFactor - targetValue;
        const double derivative = (1.0 - estimate) * exponentialFactor;
        if (!(derivative > 1.0e-15)) {
            break;
        }
        const double nextEstimate = std::clamp(estimate - residual / derivative, 0.0, 1.0 - 1.0e-12);
        if (std::abs(nextEstimate - estimate) <= 1.0e-15) {
            return nextEstimate;
        }
        estimate = nextEstimate;
    }
    return estimate;
}

// Evaluates Chyba, Thomas & Zahnle (1993) / Hills & Goda (1993) / Collins, Melosh & Marcus (2005, Eqs. 7-18)
// atmospheric aerodynamic deceleration, stagnation ram-pressure fragmentation (rho(z_*) * v^2 = Y_i), pancake lateral
// dispersion to f_p = 7 L_0, and exact airburst vs. decelerated surface impact kinetic-energy partitioning.
// Exact vacuum invariance: returns unmodified pre-entry speed and zero atmospheric heating when air density <= 0.
[[nodiscard]] inline BolideAtmosphericEntryResult evaluateBolideAtmosphericEntry(
    const PhysicalBolideImpactEvent& bolide, double surfaceAirDensityKilogramsPerCubicMeter,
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

// Evaluates Holsapple (1993) / Collins, Melosh & Marcus (2005) vacuum final crater diameter [m] on competent rock
// for inverting crater diameter bands [D_min, D_max] into physical projectile diameter bounds [L_min, L_max].
[[nodiscard]] inline double computeVacuumCraterFinalDiameterMeters(
    double projectileDiameterMeters, double projectileDensityKilogramsPerCubicMeter,
    double targetDensityKilogramsPerCubicMeter, double surfaceGravityMetersPerSecondSquared,
    double impactSpeedMetersPerSecond, double sineImpactAngle, double targetCohesionPascals = 20.0e6) noexcept {
    if (!(projectileDiameterMeters > 0.0) || !(projectileDensityKilogramsPerCubicMeter > 0.0) ||
        !(targetDensityKilogramsPerCubicMeter > 0.0) || !(impactSpeedMetersPerSecond > 0.0)) {
        return 0.0;
    }
    const double safeGravity = std::clamp(surfaceGravityMetersPerSecondSquared, 0.1, 100.0);
    const double speedSquared = impactSpeedMetersPerSecond * impactSpeedMetersPerSecond;
    const double projectileRadiusMeters = 0.5 * projectileDiameterMeters;
    const double gravityParameterPi2 = (safeGravity * projectileRadiusMeters) / speedSquared;
    const double strengthParameterPi3 =
        std::max(targetCohesionPascals, 1.0e5) / (targetDensityKilogramsPerCubicMeter * speedSquared);
    const double strengthExponent = 0.5 * (2.0 + piGroupCouplingExponentMu);
    const double combinedPiParameter =
        gravityParameterPi2 + piGroupStrengthCouplingCoefficient * std::pow(strengthParameterPi3, strengthExponent);
    const double densityFactor =
        std::cbrt(projectileDensityKilogramsPerCubicMeter / targetDensityKilogramsPerCubicMeter);
    const double angleFactor = std::cbrt(std::clamp(sineImpactAngle, 1.0e-3, 1.0));
    const double transientDiameterMeters =
        piGroupTransientDiameterCoefficient * projectileDiameterMeters * densityFactor * angleFactor *
        std::pow(std::max(combinedPiParameter, 1.0e-18), -piGroupGravityExponentBeta);
    const double transitionDiameterMeters = computeSimpleToComplexTransitionDiameterMeters(safeGravity);
    const double simpleFinalDiameterMeters = simpleRimToTransientDiameterRatio * transientDiameterMeters;
    const double complexFinalDiameterMeters =
        complexRimToTransientDiameterCoefficient * transientDiameterMeters *
        std::pow(std::max(transientDiameterMeters / transitionDiameterMeters, 1.0),
                 complexRimTransientDiameterExponent - 1.0);
    const double complexityBlend = computeCraterComplexityBlend(simpleFinalDiameterMeters, safeGravity);
    return (1.0 - complexityBlend) * simpleFinalDiameterMeters +
           complexityBlend * std::max(complexFinalDiameterMeters, simpleFinalDiameterMeters);
}

// Monotonic log-space bisection solving D_final(L) == targetCraterDiameterMeters to < 1e-10 relative accuracy.
[[nodiscard]] inline double solveProjectileDiameterForCraterDiameterMeters(
    double targetCraterDiameterMeters, double projectileDensityKilogramsPerCubicMeter,
    double targetDensityKilogramsPerCubicMeter, double surfaceGravityMetersPerSecondSquared,
    double impactSpeedMetersPerSecond, double sineImpactAngle) noexcept {
    if (!(targetCraterDiameterMeters > 0.0)) {
        return 0.0;
    }
    double lowerLogarithm = std::log(0.05);
    double upperLogarithm = std::log(50'000.0);
    for (int iteration = 0; iteration < 40; ++iteration) {
        const double midpointLogarithm = 0.5 * (lowerLogarithm + upperLogarithm);
        const double diameterEstimate = computeVacuumCraterFinalDiameterMeters(
            std::exp(midpointLogarithm), projectileDensityKilogramsPerCubicMeter, targetDensityKilogramsPerCubicMeter,
            surfaceGravityMetersPerSecondSquared, impactSpeedMetersPerSecond, sineImpactAngle);
        if (diameterEstimate < targetCraterDiameterMeters) {
            lowerLogarithm = midpointLogarithm;
        } else {
            upperLogarithm = midpointLogarithm;
        }
    }
    return std::exp(0.5 * (lowerLogarithm + upperLogarithm));
}

// Evaluates the exact three-regime broken power-law atmospheric entry transmission fraction in [0, 1] for one species
// across projectile diameter interval [minimumDiameter, maximumDiameter].
[[nodiscard]] inline double computeSpeciesAtmosphericTransmissionOnProjectileRange(
    double surfaceAirDensityKilogramsPerCubicMeter, double scaleHeightMeters, double nominalSpeedMetersPerSecond,
    double entryAngleRadians, double projectileDensityKilogramsPerCubicMeter, double minimumDiameterMeters,
    double maximumDiameterMeters, double minimumTargetCraterDiameterMeters = 0.0,
    double surfaceGravityMetersPerSecondSquared = earthReferenceSurfaceGravityMetersPerSecondSquared,
    double targetDensityKilogramsPerCubicMeter = 2950.0) noexcept {
    if (!(maximumDiameterMeters > minimumDiameterMeters) || !(minimumDiameterMeters > 0.0)) {
        return 0.0;
    }
    const double totalCumulativeSpan = evaluateModernEarthNormalizedCumulativeRate(minimumDiameterMeters) -
                                       evaluateModernEarthNormalizedCumulativeRate(maximumDiameterMeters);
    if (!(totalCumulativeSpan > 0.0)) {
        return 0.0;
    }
    const double scaleHeight = std::max(scaleHeightMeters, 100.0);
    const double sineAngle = std::clamp(std::sin(entryAngleRadians), 1.0e-3, 1.0);
    const auto evaluateEntryAtDiameter = [&](double diameterMeters) noexcept -> BolideAtmosphericEntryResult {
        const double mass = projectileDensityKilogramsPerCubicMeter * (std::numbers::pi / 6.0) * diameterMeters *
                            diameterMeters * diameterMeters;
        PhysicalBolideImpactEvent probe{};
        probe.projectileMassKilograms = mass;
        probe.projectileDensityKilogramsPerCubicMeter = projectileDensityKilogramsPerCubicMeter;
        probe.impactSpeedMetersPerSecond = nominalSpeedMetersPerSecond;
        probe.impactAngleRadians = entryAngleRadians;
        probe.kineticEnergyJoules = 0.5 * mass * nominalSpeedMetersPerSecond * nominalSpeedMetersPerSecond;
        return evaluateBolideAtmosphericEntry(probe, surfaceAirDensityKilogramsPerCubicMeter, scaleHeight);
    };
    const auto survivesToCrater = [&](double diameterMeters) noexcept -> bool {
        const auto entry = evaluateEntryAtDiameter(diameterMeters);
        if (entry.airburstOccurred ||
            entry.surfaceImpactSpeedMetersPerSecond < minimumCrateringSurfaceSpeedMetersPerSecond) {
            return false;
        }
        if (minimumTargetCraterDiameterMeters > 0.0) {
            return computeVacuumCraterFinalDiameterMeters(
                       diameterMeters, projectileDensityKilogramsPerCubicMeter, targetDensityKilogramsPerCubicMeter,
                       surfaceGravityMetersPerSecondSquared, entry.surfaceImpactSpeedMetersPerSecond,
                       sineAngle) >= minimumTargetCraterDiameterMeters;
        }
        return true;
    };
    const auto survivesIntactToCrater = [&](double diameterMeters) noexcept -> bool {
        const double dragDensityScale = (1.5 * bolideAtmosphericDragCoefficient * scaleHeight) /
                                        (projectileDensityKilogramsPerCubicMeter * diameterMeters * sineAngle);
        const double surfaceSpeed =
            nominalSpeedMetersPerSecond *
            std::exp(-std::min(0.5 * dragDensityScale * surfaceAirDensityKilogramsPerCubicMeter, 700.0));
        if (surfaceSpeed < minimumCrateringSurfaceSpeedMetersPerSecond) {
            return false;
        }
        if (minimumTargetCraterDiameterMeters > 0.0) {
            return computeVacuumCraterFinalDiameterMeters(diameterMeters, projectileDensityKilogramsPerCubicMeter,
                                                          targetDensityKilogramsPerCubicMeter,
                                                          surfaceGravityMetersPerSecondSquared, surfaceSpeed,
                                                          sineAngle) >= minimumTargetCraterDiameterMeters;
        }
        return true;
    };
    const auto evaluateDeceleratedCraterDiameter = [&](double diameterMeters) noexcept -> double {
        const auto entry = evaluateEntryAtDiameter(diameterMeters);
        if (entry.airburstOccurred ||
            entry.surfaceImpactSpeedMetersPerSecond < minimumCrateringSurfaceSpeedMetersPerSecond) {
            return 0.0;
        }
        return computeVacuumCraterFinalDiameterMeters(
            diameterMeters, projectileDensityKilogramsPerCubicMeter, targetDensityKilogramsPerCubicMeter,
            surfaceGravityMetersPerSecondSquared, entry.surfaceImpactSpeedMetersPerSecond, sineAngle);
    };
    const auto evaluateAscendingSearchObjective = [&](double diameterMeters) noexcept -> double {
        const auto entry = evaluateEntryAtDiameter(diameterMeters);
        if (entry.airburstOccurred) {
            // Strictly decreasing with airburst altitude on ascending-z_b so golden-section search never stalls on a
            // flat zero plateau when an airburst region covers a wide suffix of [fragmentedSearchLower,
            // ascendingUpper].
            return -1.0e6 - std::max(entry.airburstAltitudeMeters, 0.0);
        }
        if (entry.surfaceImpactSpeedMetersPerSecond < minimumCrateringSurfaceSpeedMetersPerSecond) {
            return entry.surfaceImpactSpeedMetersPerSecond - minimumCrateringSurfaceSpeedMetersPerSecond;
        }
        return computeVacuumCraterFinalDiameterMeters(
            diameterMeters, projectileDensityKilogramsPerCubicMeter, targetDensityKilogramsPerCubicMeter,
            surfaceGravityMetersPerSecondSquared, entry.surfaceImpactSpeedMetersPerSecond, sineAngle);
    };

    // Split [minimumDiameter, maximumDiameter] at the exact fragmentation onset boundary where BOTH I_f < 1 and
    // breakupAirDensity(L) < surfaceAirDensity hold. Since breakupAirDensity(x) = (Y / v_0^2) * exp(x) decreases
    // strictly monotonically as x decreases from 1 -> 0+ (equivalently L(x) = L_intact * exp(x - 1) / x increases from
    // L_intact -> +inf):
    // - If rho_0 <= Y / v_0^2, no projectile fragments and the entire interval reaches the surface intact.
    // - If Y / v_0^2 < rho_0 < e * Y / v_0^2, fragmentation starts at L_onset = L(ln(rho_0 * v_0^2 / Y)) > L_intact;
    //   every L <= L_onset reaches the surface intact.
    // - If rho_0 >= e * Y / v_0^2, fragmentation starts at L_intact.
    const double yieldStrength = computeBolideYieldStrengthPascals(projectileDensityKilogramsPerCubicMeter);
    const double nominalSpeedSquared = nominalSpeedMetersPerSecond * nominalSpeedMetersPerSecond;
    const double intactBreakupBoundaryDiameter =
        (1.5 * std::numbers::e * bolideAtmosphericDragCoefficient * scaleHeight * yieldStrength) /
        (projectileDensityKilogramsPerCubicMeter * sineAngle * nominalSpeedSquared);
    const double yieldOverSpeedSquared = yieldStrength / nominalSpeedSquared;
    double effectiveIntactBoundaryDiameter = intactBreakupBoundaryDiameter;
    if (surfaceAirDensityKilogramsPerCubicMeter <= yieldOverSpeedSquared) {
        effectiveIntactBoundaryDiameter = std::numeric_limits<double>::infinity();
    } else if (surfaceAirDensityKilogramsPerCubicMeter < std::numbers::e * yieldOverSpeedSquared) {
        const double onsetBreakupProduct = std::log(surfaceAirDensityKilogramsPerCubicMeter / yieldOverSpeedSquared);
        if (onsetBreakupProduct > 0.0) {
            const double onsetDiameter =
                intactBreakupBoundaryDiameter * (std::exp(onsetBreakupProduct - 1.0) / onsetBreakupProduct);
            effectiveIntactBoundaryDiameter = std::max(intactBreakupBoundaryDiameter, onsetDiameter);
        } else {
            effectiveIntactBoundaryDiameter = std::numeric_limits<double>::infinity();
        }
    }
    double survivingCumulativeSpan = 0.0;

    // 1. Intact sub-interval [minimumDiameter, min(effectiveIntactBoundaryDiameter, maximumDiameter)]:
    //    v_intact(L) = v_0 * exp(-0.75 * C_D * H * rho_0 / (rho_i * L * sin(theta))) and D_final(L, v_intact(L)) both
    //    increase strictly monotonically with L. Evaluating intact drag directly avoids a 1-ULP I_f < 1 cliff at
    //    L_intact.
    const double intactUpperDiameter = std::min(effectiveIntactBoundaryDiameter, maximumDiameterMeters);
    if (intactUpperDiameter > minimumDiameterMeters) {
        if (minimumTargetCraterDiameterMeters > 0.0) {
            if (survivesIntactToCrater(intactUpperDiameter)) {
                double intactLowerDiameter = minimumDiameterMeters;
                if (!survivesIntactToCrater(minimumDiameterMeters)) {
                    double lowerLogarithm = std::log(minimumDiameterMeters);
                    double upperLogarithm = std::log(intactUpperDiameter);
                    for (int iteration = 0; iteration < 32; ++iteration) {
                        const double midpointLogarithm = 0.5 * (lowerLogarithm + upperLogarithm);
                        if (survivesIntactToCrater(std::exp(midpointLogarithm))) {
                            upperLogarithm = midpointLogarithm;
                        } else {
                            lowerLogarithm = midpointLogarithm;
                        }
                    }
                    intactLowerDiameter = std::exp(upperLogarithm);
                }
                if (intactUpperDiameter > intactLowerDiameter) {
                    survivingCumulativeSpan += evaluateModernEarthNormalizedCumulativeRate(intactLowerDiameter) -
                                               evaluateModernEarthNormalizedCumulativeRate(intactUpperDiameter);
                }
            }
        } else {
            const double speedLogarithmRatio =
                std::log(nominalSpeedMetersPerSecond / minimumCrateringSurfaceSpeedMetersPerSecond);
            const double intactMinimumSurvivalDiameter =
                (0.75 * bolideAtmosphericDragCoefficient * scaleHeight * surfaceAirDensityKilogramsPerCubicMeter) /
                (projectileDensityKilogramsPerCubicMeter * sineAngle * speedLogarithmRatio);
            const double intactLowerDiameter = std::max(minimumDiameterMeters, intactMinimumSurvivalDiameter);
            if (intactUpperDiameter > intactLowerDiameter) {
                survivingCumulativeSpan += evaluateModernEarthNormalizedCumulativeRate(intactLowerDiameter) -
                                           evaluateModernEarthNormalizedCumulativeRate(intactUpperDiameter);
            }
        }
    }

    // 2. Fragmentation sub-interval [max(minimumDiameter, effectiveIntactBoundaryDiameter), maximumDiameter]
    //    (I_f < 1.0 and rho_b(L) < rho_0): in Lambert-W root x in (0, 1) with L(x) = L_intact * exp(x - 1) / x,
    //    airburst altitude z_b(x) achieves its unique maximum at x_peak solving x^2 * exp(-x/2) = 2 * A * (1 - x).
    //    Splitting at L_peak = L(x_peak) yields an ascending-z_b sub-interval [L_frag_low, min(L_peak, L_max)]
    //    (monotonic True -> False for minimumTargetCraterDiameterMeters == 0, unimodal for > 0) and a descending-z_b
    //    sub-interval [max(L_frag_low, L_peak), L_max] (strictly monotonic False -> True).
    const double fragmentedSearchLower = std::max(minimumDiameterMeters, effectiveIntactBoundaryDiameter);
    if (fragmentedSearchLower < maximumDiameterMeters) {
        const double pancakeSpreadRoot = std::sqrt(bolidePancakeDisruptionFactor * bolidePancakeDisruptionFactor - 1.0);
        const double spreadingDimensionlessParameter =
            (0.75 * pancakeSpreadRoot / nominalSpeedMetersPerSecond) *
            std::sqrt((bolideAtmosphericDragCoefficient * yieldStrength) / projectileDensityKilogramsPerCubicMeter);
        const double rightHandScale = 2.0 * spreadingDimensionlessParameter;
        double peakRoot = 0.5;
        for (int iteration = 0; iteration < 12; ++iteration) {
            const double halfExponential = std::exp(-0.5 * peakRoot);
            const double residual = peakRoot * peakRoot * halfExponential - rightHandScale * (1.0 - peakRoot);
            const double derivative = peakRoot * (2.0 - 0.5 * peakRoot) * halfExponential + rightHandScale;
            const double nextRoot =
                std::clamp(peakRoot - residual / std::max(derivative, 1.0e-15), 1.0e-12, 1.0 - 1.0e-12);
            if (std::abs(nextRoot - peakRoot) <= 1.0e-15) {
                peakRoot = nextRoot;
                break;
            }
            peakRoot = nextRoot;
        }
        const double peakAirburstDiameter = intactBreakupBoundaryDiameter * (std::exp(peakRoot - 1.0) / peakRoot);

        // 2a. Ascending-z_b sub-interval [fragmentedSearchLower, min(peakAirburstDiameter, maximumDiameter)]:
        const double ascendingUpper = std::min(peakAirburstDiameter, maximumDiameterMeters);
        if (ascendingUpper > fragmentedSearchLower) {
            const double ascendingProbeLower = std::min(ascendingUpper, fragmentedSearchLower * (1.0 + 1.0e-9));
            if (minimumTargetCraterDiameterMeters > 0.0) {
                double bestDiameterMeters = ascendingProbeLower;
                double bestCraterDiameterMeters = evaluateDeceleratedCraterDiameter(ascendingProbeLower);
                const double upperCraterDiameterMeters = evaluateDeceleratedCraterDiameter(ascendingUpper);
                if (upperCraterDiameterMeters > bestCraterDiameterMeters) {
                    bestDiameterMeters = ascendingUpper;
                    bestCraterDiameterMeters = upperCraterDiameterMeters;
                }
                if (ascendingUpper > ascendingProbeLower) {
                    constexpr double goldenRatioConjugate = 0.6180339887498948482;
                    double searchLowerLogarithm = std::log(ascendingProbeLower);
                    double searchUpperLogarithm = std::log(ascendingUpper);
                    double leftInteriorLogarithm =
                        searchUpperLogarithm - goldenRatioConjugate * (searchUpperLogarithm - searchLowerLogarithm);
                    double rightInteriorLogarithm =
                        searchLowerLogarithm + goldenRatioConjugate * (searchUpperLogarithm - searchLowerLogarithm);
                    double leftObjective = evaluateAscendingSearchObjective(std::exp(leftInteriorLogarithm));
                    double rightObjective = evaluateAscendingSearchObjective(std::exp(rightInteriorLogarithm));
                    for (int iteration = 0; iteration < 40; ++iteration) {
                        if (leftObjective < rightObjective) {
                            searchLowerLogarithm = leftInteriorLogarithm;
                            leftInteriorLogarithm = rightInteriorLogarithm;
                            leftObjective = rightObjective;
                            rightInteriorLogarithm =
                                searchLowerLogarithm +
                                goldenRatioConjugate * (searchUpperLogarithm - searchLowerLogarithm);
                            rightObjective = evaluateAscendingSearchObjective(std::exp(rightInteriorLogarithm));
                        } else {
                            searchUpperLogarithm = rightInteriorLogarithm;
                            rightInteriorLogarithm = leftInteriorLogarithm;
                            rightObjective = leftObjective;
                            leftInteriorLogarithm =
                                searchUpperLogarithm -
                                goldenRatioConjugate * (searchUpperLogarithm - searchLowerLogarithm);
                            leftObjective = evaluateAscendingSearchObjective(std::exp(leftInteriorLogarithm));
                        }
                    }
                    const double candidateBestDiameter = std::exp(0.5 * (searchLowerLogarithm + searchUpperLogarithm));
                    const double candidateCraterDiameter = evaluateDeceleratedCraterDiameter(candidateBestDiameter);
                    if (candidateCraterDiameter > bestCraterDiameterMeters) {
                        bestDiameterMeters = candidateBestDiameter;
                        bestCraterDiameterMeters = candidateCraterDiameter;
                    }
                }
                if (bestCraterDiameterMeters >= minimumTargetCraterDiameterMeters) {
                    double ascendingEnterDiameter = fragmentedSearchLower;
                    if (!survivesToCrater(ascendingProbeLower)) {
                        double enterLowerLogarithm = std::log(ascendingProbeLower);
                        double enterUpperLogarithm = std::log(bestDiameterMeters);
                        for (int iteration = 0; iteration < 32; ++iteration) {
                            const double midpointLogarithm = 0.5 * (enterLowerLogarithm + enterUpperLogarithm);
                            if (survivesToCrater(std::exp(midpointLogarithm))) {
                                enterUpperLogarithm = midpointLogarithm;
                            } else {
                                enterLowerLogarithm = midpointLogarithm;
                            }
                        }
                        ascendingEnterDiameter = std::exp(enterUpperLogarithm);
                    }
                    double ascendingExitDiameter = ascendingUpper;
                    if (!survivesToCrater(ascendingUpper)) {
                        double exitLowerLogarithm = std::log(bestDiameterMeters);
                        double exitUpperLogarithm = std::log(ascendingUpper);
                        for (int iteration = 0; iteration < 32; ++iteration) {
                            const double midpointLogarithm = 0.5 * (exitLowerLogarithm + exitUpperLogarithm);
                            if (survivesToCrater(std::exp(midpointLogarithm))) {
                                exitLowerLogarithm = midpointLogarithm;
                            } else {
                                exitUpperLogarithm = midpointLogarithm;
                            }
                        }
                        ascendingExitDiameter = std::exp(exitLowerLogarithm);
                    }
                    if (ascendingExitDiameter > ascendingEnterDiameter) {
                        survivingCumulativeSpan += evaluateModernEarthNormalizedCumulativeRate(ascendingEnterDiameter) -
                                                   evaluateModernEarthNormalizedCumulativeRate(ascendingExitDiameter);
                    }
                }
            } else if (survivesToCrater(ascendingProbeLower)) {
                if (survivesToCrater(ascendingUpper)) {
                    survivingCumulativeSpan += evaluateModernEarthNormalizedCumulativeRate(fragmentedSearchLower) -
                                               evaluateModernEarthNormalizedCumulativeRate(ascendingUpper);
                } else {
                    double lowerDiameterLogarithm = std::log(ascendingProbeLower);
                    double upperDiameterLogarithm = std::log(ascendingUpper);
                    for (int iteration = 0; iteration < 32; ++iteration) {
                        const double midpointDiameterLogarithm =
                            0.5 * (lowerDiameterLogarithm + upperDiameterLogarithm);
                        if (survivesToCrater(std::exp(midpointDiameterLogarithm))) {
                            lowerDiameterLogarithm = midpointDiameterLogarithm;
                        } else {
                            upperDiameterLogarithm = midpointDiameterLogarithm;
                        }
                    }
                    const double ascendingCutoffDiameter = std::exp(lowerDiameterLogarithm);
                    if (ascendingCutoffDiameter > fragmentedSearchLower) {
                        survivingCumulativeSpan += evaluateModernEarthNormalizedCumulativeRate(fragmentedSearchLower) -
                                                   evaluateModernEarthNormalizedCumulativeRate(ascendingCutoffDiameter);
                    }
                }
            }
        }

        // 2b. Descending-z_b sub-interval [max(fragmentedSearchLower, peakAirburstDiameter), maximumDiameter]:
        const double descendingLower = std::max(fragmentedSearchLower, peakAirburstDiameter);
        if (descendingLower < maximumDiameterMeters) {
            const double descendingProbeLower = std::min(maximumDiameterMeters, descendingLower * (1.0 + 1.0e-9));
            if (survivesToCrater(descendingProbeLower)) {
                survivingCumulativeSpan += evaluateModernEarthNormalizedCumulativeRate(descendingLower) -
                                           evaluateModernEarthNormalizedCumulativeRate(maximumDiameterMeters);
            } else if (survivesToCrater(maximumDiameterMeters)) {
                double lowerDiameterLogarithm = std::log(descendingProbeLower);
                double upperDiameterLogarithm = std::log(maximumDiameterMeters);
                for (int iteration = 0; iteration < 32; ++iteration) {
                    const double midpointDiameterLogarithm = 0.5 * (lowerDiameterLogarithm + upperDiameterLogarithm);
                    if (survivesToCrater(std::exp(midpointDiameterLogarithm))) {
                        upperDiameterLogarithm = midpointDiameterLogarithm;
                    } else {
                        lowerDiameterLogarithm = midpointDiameterLogarithm;
                    }
                }
                const double fragmentedSurvivalDiameter = std::exp(upperDiameterLogarithm);
                if (fragmentedSurvivalDiameter < maximumDiameterMeters) {
                    survivingCumulativeSpan += evaluateModernEarthNormalizedCumulativeRate(fragmentedSurvivalDiameter) -
                                               evaluateModernEarthNormalizedCumulativeRate(maximumDiameterMeters);
                }
            }
        }
    }

    return std::clamp(survivingCumulativeSpan / totalCumulativeSpan, 0.0, 1.0);
}

// Evaluates the analytical fraction in [0, 1] of nominal >= 1 km-crater impactors over DeRivean's authoritative
// broken power-law band [L_nom = 37.3 m, L_max = 30 km] (Brown et al. 2002 -2.70 below 100 m; Stuart & Binzel 2004 /
// Neukum et al. 2001 -2.08 above 100 m) that penetrate the atmosphere without airbursting or stalling below
// hypervelocity cratering speed, resolving intact (I_f >= 1) and fragmented (I_f < 1) sub-intervals separately across
// chondritic silicate (92%) and metallic iron (8%) populations.
// Exact vacuum invariance: returns 1.0 identically when surface air density <= 0.
[[nodiscard]] inline double computeAtmosphericMesoscaleFluenceTransmission(
    double surfaceAirDensityKilogramsPerCubicMeter, double atmosphericScaleHeightMeters,
    double escapeVelocityMetersPerSecond, double silicateDensityKilogramsPerCubicMeter = 3300.0,
    double metallicDensityKilogramsPerCubicMeter = 7874.0) noexcept {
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
[[nodiscard]] inline std::array<double, mesoscaleBandCount> computeAtmosphericMesoscaleBandFluenceTransmissions(
    double surfaceAirDensityKilogramsPerCubicMeter, double atmosphericScaleHeightMeters,
    double escapeVelocityMetersPerSecond,
    double surfaceGravityMetersPerSecondSquared = earthReferenceSurfaceGravityMetersPerSecondSquared,
    double targetDensityKilogramsPerCubicMeter = 2950.0, double silicateDensityKilogramsPerCubicMeter = 3300.0,
    double metallicDensityKilogramsPerCubicMeter = 7874.0) noexcept {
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
