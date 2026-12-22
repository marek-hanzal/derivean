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
    // Hydrostatic surface atmospheric density [kg/m^3] and isothermal scale height [m] (0.0 = exact vacuum control).
    double surfaceAtmosphericDensityKilogramsPerCubicMeter = 0.0;
    double atmosphericScaleHeightMeters = 8'400.0;
};

// Complete physical surface response of one incoming bolide (Holsapple 1993; Chyba, Thomas & Zahnle 1993; Hills & Goda
// 1993; Collins, Melosh & Marcus 2005; O'Keefe & Ahrens 1977; Pierazzo & Melosh 2000; Melosh 1989; O'Neill et al.
// 2017). Satisfies exact 100% mass and kinetic-energy accounting:
//   accretedMassKilograms + escapedMassKilograms == bolide.projectileMassKilograms
//   impactMeltEnthalpyJoules + residualShockHeatEnergyJoules + seismicRadiatedEnergyJoules +
//   ejectaAndExcavationEnergyJoules + escapedEjectaKineticEnergyJoules + atmosphericHeatingEnergyJoules ==
//   deliveredKineticEnergyJoules.
struct BolideImpactSurfaceResponse {
    bool hitSolidCrust = false;
    bool airburstOccurred = false;
    double airburstAltitudeMeters = 0.0;
    double surfaceImpactSpeedMetersPerSecond = 0.0;
    double solidCrustCompetenceFactor = 0.0;
    double projectileDiameterMeters = 0.0;
    double escapeMassFraction = 0.0;
    double accretedMassKilograms = 0.0;
    double escapedMassKilograms = 0.0;
    double accretedVolumeCubicMeters = 0.0;
    double deliveredKineticEnergyJoules = 0.0;
    double surfaceDeliveredKineticEnergyJoules = 0.0;
    double atmosphericHeatingEnergyJoules = 0.0;
    double shockThermalEnergyJoules = 0.0;
    double impactMeltEnthalpyJoules = 0.0;
    double residualShockHeatEnergyJoules = 0.0;
    double seismicRadiatedEnergyJoules = 0.0;
    double ejectaAndExcavationEnergyJoules = 0.0;
    double escapedEjectaKineticEnergyJoules = 0.0;
    double impactMeltVolumeCubicMeters = 0.0;
    double peakShockPressurePascals = 0.0;
    double transientCraterDiameterMeters = 0.0;
    double rawFinalRimDiameterMeters = 0.0;
    double finalRimDiameterMeters = 0.0;
    double dispersalRadiusMeters = 0.0;
    double lithosphericPenetrationRatio = 0.0;
    bool triggersLithosphericPlateCracking = false;
};

// Smooth C^1 solid-crust load-bearing competence in [0, 1] across thermal melting [solidus, liquidus] and
// crystal-suspension percolation mobility [0.25, 0.75] (eliminates discontinuous 1,320 K / 0.5 mobility cliffs).
[[nodiscard]] double computeSolidCrustCompetenceFactor(double surfaceSkinTemperatureKelvin,
                                                       double structuralSolidusTemperatureKelvin,
                                                       double structuralLiquidusTemperatureKelvin,
                                                       double surfaceFluidMobilityFactor) noexcept;

// Evaluates authoritative composition-aware crustal effective shear viscosity [Pa*s] directly via ShearViscosity.cpp
// (Gleason & Tullis 1995 felsic, Mackwell et al. 1998 basalt, Frost & Ashby 1982 iron, and Costa et al. 2009 melt
// softening) from explicit felsic and iron mass fractions rather than bulk density, preventing iron-enriched felsic
// crust from ever being misclassified as dry basalt.
[[nodiscard]] double computeCrustalRelaxationViscosityPascalSeconds(double felsicMassFraction, double ironMassFraction,
                                                                    double pressurePascals, double temperatureKelvin,
                                                                    double solidusTemperatureKelvin,
                                                                    double liquidusTemperatureKelvin,
                                                                    double surfaceFluidMobilityFactor) noexcept;

// Evaluates Pi-group transient/final crater scaling, accreted projectile mass, shock heating, Pierazzo-Melosh
// impact melt volume, and peak shock pressure for any bolide hitting either solid crust or molten magma ocean.
[[nodiscard]] BolideImpactSurfaceResponse computeBolideImpactResponse(
    const PhysicalBolideImpactEvent& bolide, const LocalImpactTargetProperties& target) noexcept;

// Evaluates continuous Melosh (1989) spherical shock-wave attenuation P(r) > sigma_y through-lithosphere brittle
// fracture damage increment at distance r around a basin-forming impact (smooth C^1 onset from 0.0 with zero
// procedural radial cookie-cutter wedges).
[[nodiscard]] double evaluateGiantImpactCookieCrackDamage(
    double radialDistanceMeters, double azimuthRadians, double rimRadiusMeters, double projectileDiameterMeters,
    double peakShockPressurePascals, double targetYieldStressPascals, std::uint64_t impactFractureSeed,
    double lithosphericPenetrationRatio = 1.0, double solidCrustCompetenceFactor = 1.0) noexcept;

} // namespace derivean::simulation::crustalImpacts
