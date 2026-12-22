#include "crustal-impacts/fn/EvaluateBolideAtmosphericEntry.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::crustalImpacts {

// Collins, Melosh & Marcus (2005) Eq. 8 empirical impactor yield strength Y_i [Pa] from bulk density rho_i [kg/m^3]:
//   log10(Y_i) = 2.107 + 0.0624 * sqrt(rho_i)
// Yields ~0.34-0.49 MPa for fractured chondrites (3000-3300 kg/m^3) and ~44 MPa for metallic iron (7874 kg/m^3).
double computeBolideYieldStrengthPascals(double projectileDensityKilogramsPerCubicMeter) noexcept {
    const double clampedDensity = std::clamp(projectileDensityKilogramsPerCubicMeter, 200.0, 20'000.0);
    return std::pow(10.0, bolideYieldStrengthLogIntercept +
                              bolideYieldStrengthDensityRootCoefficient * std::sqrt(clampedDensity));
}

// Solves the ascending Lambert-W breakup root x * exp(-x) = breakupParameter / e for x in [0, 1] to < 1e-15 accuracy,
// initialized from the Collins, Melosh & Marcus (2005) Eq. 10 polynomial-square-root approximation.
double solveAscendingLambertBreakupProduct(double breakupParameter) noexcept {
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

// Evaluates Holsapple (1993) / Collins, Melosh & Marcus (2005) vacuum final crater diameter [m] on competent rock
// for inverting crater diameter bands [D_min, D_max] into physical projectile diameter bounds [L_min, L_max].
double computeVacuumCraterFinalDiameterMeters(double projectileDiameterMeters,
                                              double projectileDensityKilogramsPerCubicMeter,
                                              double targetDensityKilogramsPerCubicMeter,
                                              double surfaceGravityMetersPerSecondSquared,
                                              double impactSpeedMetersPerSecond, double sineImpactAngle,
                                              double targetCohesionPascals) noexcept {
    return computePiGroupCraterDiameterScaling(
               projectileDiameterMeters, projectileDensityKilogramsPerCubicMeter, targetDensityKilogramsPerCubicMeter,
               surfaceGravityMetersPerSecondSquared, impactSpeedMetersPerSecond, sineImpactAngle, targetCohesionPascals)
        .rawFinalRimDiameterMeters;
}

// Monotonic log-space bisection solving D_final(L) == targetCraterDiameterMeters to < 1e-10 relative accuracy.
double solveProjectileDiameterForCraterDiameterMeters(double targetCraterDiameterMeters,
                                                      double projectileDensityKilogramsPerCubicMeter,
                                                      double targetDensityKilogramsPerCubicMeter,
                                                      double surfaceGravityMetersPerSecondSquared,
                                                      double impactSpeedMetersPerSecond,
                                                      double sineImpactAngle) noexcept {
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

} // namespace derivean::simulation::crustalImpacts
