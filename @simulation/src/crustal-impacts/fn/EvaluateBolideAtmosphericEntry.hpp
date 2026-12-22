#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "crustal-impacts/schema/BolideAtmosphericEntryResult.hpp"
#include "crustal-impacts/schema/PhysicalBolideImpactEvent.hpp"

#include <array>

namespace derivean::simulation::crustalImpacts {

// Collins, Melosh & Marcus (2005) Eq. 8 empirical impactor yield strength Y_i [Pa] from bulk density rho_i [kg/m^3].
[[nodiscard]] double computeBolideYieldStrengthPascals(double projectileDensityKilogramsPerCubicMeter) noexcept;

// Solves the ascending Lambert-W breakup root x * exp(-x) = breakupParameter / e for x in [0, 1] to < 1e-15 accuracy.
[[nodiscard]] double solveAscendingLambertBreakupProduct(double breakupParameter) noexcept;

// Evaluates Chyba, Thomas & Zahnle (1993) / Hills & Goda (1993) / Collins, Melosh & Marcus (2005, Eqs. 7-18)
// atmospheric aerodynamic deceleration, stagnation ram-pressure fragmentation, pancake lateral dispersion, and
// exact airburst vs. decelerated surface impact kinetic-energy partitioning.
[[nodiscard]] BolideAtmosphericEntryResult evaluateBolideAtmosphericEntry(
    const PhysicalBolideImpactEvent& bolide, double surfaceAirDensityKilogramsPerCubicMeter,
    double atmosphericScaleHeightMeters) noexcept;

// Evaluates Holsapple (1993) / Collins, Melosh & Marcus (2005) vacuum final crater diameter [m] on competent rock.
[[nodiscard]] double computeVacuumCraterFinalDiameterMeters(double projectileDiameterMeters,
                                                            double projectileDensityKilogramsPerCubicMeter,
                                                            double targetDensityKilogramsPerCubicMeter,
                                                            double surfaceGravityMetersPerSecondSquared,
                                                            double impactSpeedMetersPerSecond, double sineImpactAngle,
                                                            double targetCohesionPascals = 20.0e6) noexcept;

// Monotonic log-space bisection solving D_final(L) == targetCraterDiameterMeters to < 1e-10 relative accuracy.
[[nodiscard]] double solveProjectileDiameterForCraterDiameterMeters(double targetCraterDiameterMeters,
                                                                    double projectileDensityKilogramsPerCubicMeter,
                                                                    double targetDensityKilogramsPerCubicMeter,
                                                                    double surfaceGravityMetersPerSecondSquared,
                                                                    double impactSpeedMetersPerSecond,
                                                                    double sineImpactAngle) noexcept;

// Evaluates the exact three-regime broken power-law atmospheric entry transmission fraction in [0, 1] for one species
// across projectile diameter interval [minimumDiameterMeters, maximumDiameterMeters].
[[nodiscard]] double computeSpeciesAtmosphericTransmissionOnProjectileRange(
    double surfaceAirDensityKilogramsPerCubicMeter, double scaleHeightMeters, double nominalSpeedMetersPerSecond,
    double entryAngleRadians, double projectileDensityKilogramsPerCubicMeter, double minimumDiameterMeters,
    double maximumDiameterMeters, double minimumTargetCraterDiameterMeters = 0.0,
    double surfaceGravityMetersPerSecondSquared = earthReferenceSurfaceGravityMetersPerSecondSquared,
    double targetDensityKilogramsPerCubicMeter = 2950.0) noexcept;

// Evaluates the analytical fraction in [0, 1] of nominal >= 1 km-crater impactors over DeRivean's authoritative
// broken power-law band that penetrate the atmosphere without airbursting or stalling below cratering speed.
[[nodiscard]] double computeAtmosphericMesoscaleFluenceTransmission(
    double surfaceAirDensityKilogramsPerCubicMeter, double atmosphericScaleHeightMeters,
    double escapeVelocityMetersPerSecond, double silicateDensityKilogramsPerCubicMeter = 3300.0,
    double metallicDensityKilogramsPerCubicMeter = 7874.0) noexcept;

// Evaluates per-band atmospheric entry transmission in [0, 1] for each of the 5 mesoscale crater diameter bands.
[[nodiscard]] std::array<double, mesoscaleBandCount> computeAtmosphericMesoscaleBandFluenceTransmissions(
    double surfaceAirDensityKilogramsPerCubicMeter, double atmosphericScaleHeightMeters,
    double escapeVelocityMetersPerSecond,
    double surfaceGravityMetersPerSecondSquared = earthReferenceSurfaceGravityMetersPerSecondSquared,
    double targetDensityKilogramsPerCubicMeter = 2950.0, double silicateDensityKilogramsPerCubicMeter = 3300.0,
    double metallicDensityKilogramsPerCubicMeter = 7874.0) noexcept;

} // namespace derivean::simulation::crustalImpacts
