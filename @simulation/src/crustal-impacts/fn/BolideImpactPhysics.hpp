#pragma once

#include "crustal-impacts/schema/PhysicalBolideImpactEvent.hpp"

#include <cstdint>

namespace derivean::simulation::crustalImpacts {

// Local physical surface state encountered by an incoming bolide at the impact site.
struct LocalImpactTargetProperties {
    double surfaceGravityMetersPerSecondSquared = 9.81;
    double escapeVelocityMetersPerSecond = 11'186.0;
    double planetRadiusMeters = 6.371e6;
    double targetDensityKilogramsPerCubicMeter = 2950.0;
    double surfaceSkinTemperatureKelvin = 290.0;
    double structuralSolidusTemperatureKelvin = 1320.0;
    double structuralLiquidusTemperatureKelvin = 1520.0;
    double targetSpecificHeatJoulesPerKilogramKelvin = 1250.0;
    double targetLatentHeatJoulesPerKilogram = 5.5e5;
    double targetCohesionPascals = 20.0e6;
    double localPlasticDamage = 0.0;
    double lithosphereThicknessMeters = 40'000.0;
    double surfaceFluidMobilityFactor = 0.0;
};

// Complete physical surface response of one incoming bolide (Holsapple 1993; Collins, Melosh & Marcus 2005;
// Pierazzo & Melosh 2000; O'Neill et al. 2017).
struct BolideImpactSurfaceResponse {
    bool hitSolidCrust = false;
    double projectileDiameterMeters = 0.0;
    double escapeMassFraction = 0.0;
    double accretedMassKilograms = 0.0;
    double accretedVolumeCubicMeters = 0.0;
    double deliveredKineticEnergyJoules = 0.0;
    double shockThermalEnergyJoules = 0.0;
    double impactMeltEnthalpyJoules = 0.0;
    double residualShockHeatEnergyJoules = 0.0;
    double impactMeltVolumeCubicMeters = 0.0;
    double peakShockPressurePascals = 0.0;
    double transientCraterDiameterMeters = 0.0;
    double finalRimDiameterMeters = 0.0;
    double dispersalRadiusMeters = 0.0;
    double lithosphericPenetrationRatio = 0.0;
    bool triggersLithosphericPlateCracking = false;
};

// Evaluates Pi-group transient/final crater scaling, accreted projectile mass, shock heating, Pierazzo-Melosh
// impact melt volume, and peak shock pressure for any bolide hitting either solid crust or molten magma ocean.
[[nodiscard]] BolideImpactSurfaceResponse computeBolideImpactResponse(
    const PhysicalBolideImpactEvent& bolide, const LocalImpactTargetProperties& target) noexcept;

// Evaluates O'Neill et al. (2017) cavity-centered & radial lithospheric brittle fracture damage increment at distance r
// and azimuth angle around a giant impact site (zero when below cracking threshold or beyond fracture reach).
[[nodiscard]] double evaluateGiantImpactCookieCrackDamage(double radialDistanceMeters, double azimuthRadians,
                                                          double rimRadiusMeters, double projectileDiameterMeters,
                                                          double peakShockPressurePascals,
                                                          double targetYieldStressPascals,
                                                          std::uint64_t impactFractureSeed,
                                                          double lithosphericPenetrationRatio = 1.0) noexcept;

} // namespace derivean::simulation::crustalImpacts
