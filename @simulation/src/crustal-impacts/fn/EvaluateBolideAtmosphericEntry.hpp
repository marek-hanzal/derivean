// Cohesive atmospheric bolide entry & analytical mesoscale fluence screening solver (328 lines): implements Chyba,
// Thomas & Zahnle (1993), Hills & Goda (1993), and Collins, Melosh & Marcus (2005) Eqs. 7-18 (yield strength,
// Lambert-W breakup root, pancake lateral dispersion, cancellation-free expm1 spreading drag, exact KE partition, and
// three-regime broken power-law atmospheric screening across intact I_f >= 1, ascending z_b, and descending z_b).
#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "crustal-impacts/schema/BolideAtmosphericEntryResult.hpp"
#include "crustal-impacts/schema/PhysicalBolideImpactEvent.hpp"

#include <algorithm>
#include <cmath>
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

            if (airburstAltitude > 0.0) {
                result.airburstOccurred = true;
                result.surfaceImpactSpeedMetersPerSecond = 0.0;
                result.surfaceDeliveredKineticEnergyJoules = 0.0;
                result.atmosphericHeatingEnergyJoules = incomingKineticEnergy;
                return result;
            }

            // Fragmented debris pancake reaches ground before reaching f_p * L_0: integrate exact spreading drag from
            // z_* down to z = 0 using cancellation-free expm1((z_* - 0) / (2 H)).
            const double halfScaleDescent = std::min(breakupAltitude / (2.0 * scaleHeight), 30.0);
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
        }
    }

    const double speedRatio = std::clamp(surfaceSpeed / incomingSpeed, 0.0, 1.0);
    const double surfaceKineticEnergy = incomingKineticEnergy * (speedRatio * speedRatio);
    result.surfaceImpactSpeedMetersPerSecond = surfaceSpeed;
    result.surfaceDeliveredKineticEnergyJoules = surfaceKineticEnergy;
    result.atmosphericHeatingEnergyJoules = std::max(0.0, incomingKineticEnergy - surfaceKineticEnergy);
    return result;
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

    constexpr double medianRayleighApproachSpeedMetersPerSecond = 12'400.0;
    const double safeEscape = std::max(escapeVelocityMetersPerSecond, 0.0);
    const double nominalSpeed = std::sqrt(safeEscape * safeEscape + medianRayleighApproachSpeedMetersPerSecond *
                                                                        medianRayleighApproachSpeedMetersPerSecond);
    if (!(nominalSpeed > minimumCrateringSurfaceSpeedMetersPerSecond)) {
        return 0.0;
    }
    constexpr double medianEntryAngleRadians = 0.25 * std::numbers::pi;
    const double sineAngle = std::sin(medianEntryAngleRadians);
    const double scaleHeight = std::max(atmosphericScaleHeightMeters, 100.0);
    constexpr double minimumDiameter = nominalOneKilometerCraterProjectileDiameterMeters;
    constexpr double maximumDiameter = maximumExplicitBolideDiameterMeters;
    const double totalCumulativeSpan = evaluateModernEarthNormalizedCumulativeRate(minimumDiameter) -
                                       evaluateModernEarthNormalizedCumulativeRate(maximumDiameter);
    if (!(totalCumulativeSpan > 0.0)) {
        return 0.0;
    }

    const auto computeSpeciesTransmission = [&](double densityKilogramsPerCubicMeter) noexcept -> double {
        const auto survivesToCrater = [&](double diameterMeters) noexcept -> bool {
            const double mass = densityKilogramsPerCubicMeter * (std::numbers::pi / 6.0) * diameterMeters *
                                diameterMeters * diameterMeters;
            PhysicalBolideImpactEvent probe{};
            probe.projectileMassKilograms = mass;
            probe.projectileDensityKilogramsPerCubicMeter = densityKilogramsPerCubicMeter;
            probe.impactSpeedMetersPerSecond = nominalSpeed;
            probe.impactAngleRadians = medianEntryAngleRadians;
            probe.kineticEnergyJoules = 0.5 * mass * nominalSpeed * nominalSpeed;
            const auto entry =
                evaluateBolideAtmosphericEntry(probe, surfaceAirDensityKilogramsPerCubicMeter, scaleHeight);
            return !entry.airburstOccurred &&
                   entry.surfaceImpactSpeedMetersPerSecond >= minimumCrateringSurfaceSpeedMetersPerSecond;
        };

        // Split [minimumDiameter, maximumDiameter] at the exact fragmentation boundary L_intact (where I_f == 1.0):
        // survival is strictly monotonic within each sub-interval even on high-scale-height Hadean steam atmospheres.
        const double yieldStrength = computeBolideYieldStrengthPascals(densityKilogramsPerCubicMeter);
        const double intactBreakupBoundaryDiameter =
            (1.5 * std::numbers::e * bolideAtmosphericDragCoefficient * scaleHeight * yieldStrength) /
            (densityKilogramsPerCubicMeter * sineAngle * nominalSpeed * nominalSpeed);
        double survivingCumulativeSpan = 0.0;

        // 1. Intact sub-interval [minimumDiameter, min(intactBreakupBoundaryDiameter, maximumDiameter)] (I_f >= 1.0):
        //    v_surf(L) = v_0 * exp(-0.75 * C_D * H * rho_0 / (rho_i * L * sin(theta))) >= v_min has exact root.
        const double intactUpperDiameter = std::min(intactBreakupBoundaryDiameter, maximumDiameter);
        if (intactUpperDiameter > minimumDiameter) {
            const double speedLogarithmRatio = std::log(nominalSpeed / minimumCrateringSurfaceSpeedMetersPerSecond);
            const double intactMinimumSurvivalDiameter =
                (0.75 * bolideAtmosphericDragCoefficient * scaleHeight * surfaceAirDensityKilogramsPerCubicMeter) /
                (densityKilogramsPerCubicMeter * sineAngle * speedLogarithmRatio);
            const double intactLowerDiameter = std::max(minimumDiameter, intactMinimumSurvivalDiameter);
            if (intactUpperDiameter > intactLowerDiameter) {
                survivingCumulativeSpan += evaluateModernEarthNormalizedCumulativeRate(intactLowerDiameter) -
                                           evaluateModernEarthNormalizedCumulativeRate(intactUpperDiameter);
            }
        }

        // 2. Fragmentation sub-interval [max(minimumDiameter, intactBreakupBoundaryDiameter), maximumDiameter]
        //    (I_f < 1.0): in Lambert-W root x in (0, 1) with L(x) = L_intact * exp(x - 1) / x, airburst altitude
        //    z_b(x) = H * ln(rho_0 * v_0^2 / Y_i) - 2 H * ln(exp(x/2) + A * exp(x) / x) achieves its unique maximum at
        //    x_peak solving x^2 * exp(-x/2) = 2 * A * (1 - x), where A = 0.75*sqrt(f_p^2-1)/v_0 * sqrt(C_D*Y_i/rho_i).
        //    Splitting at L_peak = L(x_peak) yields two strictly monotonic sub-intervals:
        //      [L_frag_low, min(L_peak, L_max)] (ascending z_b, survival transitions True -> False) and
        //      [max(L_frag_low, L_peak), L_max] (descending z_b, survival transitions False -> True).
        const double fragmentedSearchLower = std::max(minimumDiameter, intactBreakupBoundaryDiameter);
        if (fragmentedSearchLower < maximumDiameter) {
            const double pancakeSpreadRoot =
                std::sqrt(bolidePancakeDisruptionFactor * bolidePancakeDisruptionFactor - 1.0);
            const double spreadingDimensionlessParameter =
                (0.75 * pancakeSpreadRoot / nominalSpeed) *
                std::sqrt((bolideAtmosphericDragCoefficient * yieldStrength) / densityKilogramsPerCubicMeter);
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
            //     survival is monotonically non-increasing (True -> False).
            const double ascendingUpper = std::min(peakAirburstDiameter, maximumDiameter);
            if (ascendingUpper > fragmentedSearchLower) {
                const double ascendingProbeLower = std::min(ascendingUpper, fragmentedSearchLower * (1.0 + 1.0e-9));
                if (survivesToCrater(ascendingProbeLower)) {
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
                            survivingCumulativeSpan +=
                                evaluateModernEarthNormalizedCumulativeRate(fragmentedSearchLower) -
                                evaluateModernEarthNormalizedCumulativeRate(ascendingCutoffDiameter);
                        }
                    }
                }
            }

            // 2b. Descending-z_b sub-interval [max(fragmentedSearchLower, peakAirburstDiameter), maximumDiameter]:
            //     survival is monotonically non-decreasing (False -> True).
            const double descendingLower = std::max(fragmentedSearchLower, peakAirburstDiameter);
            if (descendingLower < maximumDiameter) {
                const double descendingProbeLower = std::min(maximumDiameter, descendingLower * (1.0 + 1.0e-9));
                if (survivesToCrater(descendingProbeLower)) {
                    survivingCumulativeSpan += evaluateModernEarthNormalizedCumulativeRate(descendingLower) -
                                               evaluateModernEarthNormalizedCumulativeRate(maximumDiameter);
                } else if (survivesToCrater(maximumDiameter)) {
                    double lowerDiameterLogarithm = std::log(descendingProbeLower);
                    double upperDiameterLogarithm = std::log(maximumDiameter);
                    for (int iteration = 0; iteration < 32; ++iteration) {
                        const double midpointDiameterLogarithm =
                            0.5 * (lowerDiameterLogarithm + upperDiameterLogarithm);
                        if (survivesToCrater(std::exp(midpointDiameterLogarithm))) {
                            upperDiameterLogarithm = midpointDiameterLogarithm;
                        } else {
                            lowerDiameterLogarithm = midpointDiameterLogarithm;
                        }
                    }
                    const double fragmentedSurvivalDiameter = std::exp(upperDiameterLogarithm);
                    if (fragmentedSurvivalDiameter < maximumDiameter) {
                        survivingCumulativeSpan +=
                            evaluateModernEarthNormalizedCumulativeRate(fragmentedSurvivalDiameter) -
                            evaluateModernEarthNormalizedCumulativeRate(maximumDiameter);
                    }
                }
            }
        }

        return std::clamp(survivingCumulativeSpan / totalCumulativeSpan, 0.0, 1.0);
    };

    const double silicateTransmission = computeSpeciesTransmission(silicateDensityKilogramsPerCubicMeter);
    const double metallicTransmission = computeSpeciesTransmission(metallicDensityKilogramsPerCubicMeter);
    return std::clamp((1.0 - metallicBolidePopulationFraction) * silicateTransmission +
                          metallicBolidePopulationFraction * metallicTransmission,
                      0.0, 1.0);
}

} // namespace derivean::simulation::crustalImpacts
