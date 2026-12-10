#pragma once

#include "material/catalog/constant/ReferencePhaseProperties.hpp"
#include "material/type/MaterialProperties.hpp"

#include <algorithm>

namespace derivean::simulation::material {

// solidus = liquidus = latentHeatFusion = 0 and all silicate VFT / melt-tension fields stay 0.
constexpr MaterialProperties makeNonMeltingOrganicSolid(
    std::string_view displayName, std::uint32_t surfaceColorHex, double surfaceRoughness, double thermalEmissivity,
    double densityKilogramsPerCubicMeter, double compressiveStrengthMegapascals, double frictionAngleDegrees,
    double porosityFraction, double hydraulicConductivityMetersPerSecond, double thermalConductivityWattsPerMeterKelvin,
    double specificHeatCapacityJoulesPerKilogramKelvin) noexcept {
    MaterialProperties properties{};
    properties.displayName = displayName;
    properties.phase = MaterialPhase::Solid;
    properties.origin = MaterialOrigin::Organic;
    properties.rheologyModel = RheologyModel::RigidSolid;
    properties.drySurfaceColorHex = surfaceColorHex;
    properties.surfaceRoughness = surfaceRoughness;
    properties.thermalEmissivity = thermalEmissivity;
    properties.referenceDensityKilogramsPerCubicMeter = densityKilogramsPerCubicMeter;
    properties.thermalExpansionPerKelvin = 1.5e-5;
    properties.compressiveStrengthMegapascals = compressiveStrengthMegapascals;
    properties.cohesionKilopascals = compressiveStrengthMegapascals * 180.0;
    properties.frictionAngleDegrees = frictionAngleDegrees;
    properties.slidingFrictionCoefficient = 0.65;
    properties.loadCapacityKilograms = compressiveStrengthMegapascals * 1.6;
    properties.stableSlopeDegrees = std::min(75.0, frictionAngleDegrees + 12.0);
    properties.porosityFraction = porosityFraction;
    properties.hydraulicConductivityMetersPerSecond = hydraulicConductivityMetersPerSecond;
    properties.referenceTemperatureKelvin = 293.15;
    properties.thermalConductivityWattsPerMeterKelvin = thermalConductivityWattsPerMeterKelvin;
    properties.specificHeatCapacityJoulesPerKilogramKelvin = specificHeatCapacityJoulesPerKilogramKelvin;
    properties.basalDragCoefficient = 0.0025;
    return properties;
}

// Pure H2O Ice Ih at 273.15 K, 101.325 kPa:
// - Density 917 kg/m^3, specific heat 2097 J/(kg*K), k = 2.22 W/(m*K) (Feistel & Wagner 2006, IAPWS-06).
// - Fusion enthalpy 333,500 J/kg (Feistel 2003, p. 83 / PDF p. 41; identical to Water parent slot).
// - Broadband TIR emissivity 0.97 (Dozier & Warren 1982; Warren 1984).
// - Thermodynamic parent in PhaseEquilibrium / GPU shaders resolves Ice <-> Water to Water (slot 11)
//   so equal column mass conserves identical L_f = 333,500 J/kg across freezing and melting.
constexpr MaterialProperties makeWaterIce() noexcept {
    MaterialProperties properties{};
    properties.displayName = "Ice";
    properties.phase = MaterialPhase::Solid;
    properties.origin = MaterialOrigin::Fluid;
    properties.rheologyModel = RheologyModel::RigidSolid;
    properties.drySurfaceColorHex = 0xbfe3f2U;
    properties.surfaceRoughness = 0.22;
    properties.thermalEmissivity = 0.97;
    properties.transparencyFactor = 0.42;
    properties.referenceDensityKilogramsPerCubicMeter = 917.0;
    properties.thermalExpansionPerKelvin = 1.6e-4;
    properties.compressiveStrengthMegapascals = 8.0;
    properties.cohesionKilopascals = 8.0 * 180.0;
    properties.frictionAngleDegrees = 26.0;
    properties.slidingFrictionCoefficient = 0.10;
    properties.loadCapacityKilograms = 8.0 * 1.6;
    properties.stableSlopeDegrees = 38.0;
    properties.porosityFraction = 0.01;
    properties.hydraulicConductivityMetersPerSecond = 1.0e-11;
    properties.referenceTemperatureKelvin = 273.15;
    properties.thermalConductivityWattsPerMeterKelvin = 2.22;
    properties.specificHeatCapacityJoulesPerKilogramKelvin = 2097.0;
    properties.solidusTemperatureKelvin = 273.15;
    properties.liquidusTemperatureKelvin = 273.15;
    properties.latentHeatFusionJoulesPerKilogram = pureWaterIceLatentHeatFusionJoulesPerKilogram;
    properties.basalDragCoefficient = 0.0025;
    return properties;
}

// Seasonal settled dry snowpack at 268.15 K (-5 C), 101.325 kPa (Cuffey & Paterson 2010;
// Dozier & Warren 1982; Feistel 2003):
// - Bulk density 350 kg/m^3, porosity 0.60 (~38% solid ice volume + ~62% pore air).
// - Broadband TIR emissivity 0.985 (Dozier & Warren 1982).
// - Specific latent heat of fusion 333,500 J/kg is defined PER KILOGRAM OF SOLID ICE MASS
//   (dry snow skeleton): interstitial air represents only ~0.22% of bulk mass at 350 kg/m^3, so
//   melting 1 kg of dry snow consumes the pure-ice fusion enthalpy within 0.2%. For wet snow-water
//   mixtures with liquid mass fraction w_liquid, effective fusion enthalpy scales as (1 - w_liquid) * L_f.
//   Note: GranularCoulomb entries currently execute granular arrest without GPU melt transition.
constexpr MaterialProperties makeDrySnow() noexcept {
    MaterialProperties properties{};
    properties.displayName = "Snow";
    properties.phase = MaterialPhase::Granular;
    properties.origin = MaterialOrigin::Unconsolidated;
    properties.rheologyModel = RheologyModel::GranularCoulomb;
    properties.drySurfaceColorHex = 0xf4f7faU;
    properties.surfaceRoughness = 0.95;
    properties.thermalEmissivity = 0.985;
    properties.referenceDensityKilogramsPerCubicMeter = 350.0;
    properties.thermalExpansionPerKelvin = 1.6e-4;
    properties.cohesionKilopascals = 1.0;
    properties.frictionAngleDegrees = 38.0;
    properties.slidingFrictionCoefficient = 0.30;
    properties.loadCapacityKilograms = 6.0;
    properties.stableSlopeDegrees = 38.0;
    properties.porosityFraction = 0.60;
    properties.hydraulicConductivityMetersPerSecond = 1.0e-4;
    properties.referenceTemperatureKelvin = 268.15;
    properties.thermalConductivityWattsPerMeterKelvin = 0.25;
    properties.specificHeatCapacityJoulesPerKilogramKelvin = 2090.0;
    properties.solidusTemperatureKelvin = 273.15;
    properties.liquidusTemperatureKelvin = 273.15;
    properties.latentHeatFusionJoulesPerKilogram = pureWaterIceLatentHeatFusionJoulesPerKilogram;
    properties.referenceDynamicViscosityPascalSeconds = 0.5;
    properties.basalDragCoefficient = 0.008;
    properties.grainSizeMeters = 1.0e-3;
    return properties;
}

// Unconsolidated mineral silicate sediments and regolith (Schon 2015; Savage & Hutter 1989;
// Salisbury & D'Aria 1992 broadband TIR emissivity). VFT melt parameters remain 0 because
// GranularCoulomb rheology does not execute VFT melt flow or GPU phase transition.
constexpr MaterialProperties makeSilicateGranular(
    std::string_view displayName, std::uint32_t surfaceColorHex, double surfaceRoughness, double thermalEmissivity,
    double densityKilogramsPerCubicMeter, double frictionAngleDegrees, double cohesionKilopascals,
    double porosityFraction, double hydraulicConductivityMetersPerSecond, double thermalConductivityWattsPerMeterKelvin,
    double specificHeatCapacityJoulesPerKilogramKelvin, double solidusTemperatureKelvin,
    double liquidusTemperatureKelvin, double grainSizeMeters) noexcept {
    MaterialProperties properties{};
    properties.displayName = displayName;
    properties.phase = MaterialPhase::Granular;
    properties.origin = MaterialOrigin::Unconsolidated;
    properties.rheologyModel = RheologyModel::GranularCoulomb;
    properties.drySurfaceColorHex = surfaceColorHex;
    properties.surfaceRoughness = surfaceRoughness;
    properties.thermalEmissivity = thermalEmissivity;
    properties.referenceDensityKilogramsPerCubicMeter = densityKilogramsPerCubicMeter;
    properties.thermalExpansionPerKelvin = 2.0e-5;
    properties.cohesionKilopascals = cohesionKilopascals;
    properties.frictionAngleDegrees = frictionAngleDegrees;
    properties.slidingFrictionCoefficient = 0.62;
    properties.loadCapacityKilograms = std::max(6.0, densityKilogramsPerCubicMeter * 0.015);
    properties.stableSlopeDegrees = frictionAngleDegrees;
    properties.porosityFraction = porosityFraction;
    properties.hydraulicConductivityMetersPerSecond = hydraulicConductivityMetersPerSecond;
    properties.referenceTemperatureKelvin = 285.0;
    properties.thermalConductivityWattsPerMeterKelvin = thermalConductivityWattsPerMeterKelvin;
    properties.specificHeatCapacityJoulesPerKilogramKelvin = specificHeatCapacityJoulesPerKilogramKelvin;
    properties.solidusTemperatureKelvin = solidusTemperatureKelvin;
    properties.liquidusTemperatureKelvin = liquidusTemperatureKelvin;
    // Reference quartz-feldspar silicate grain fusion enthalpy (inactive while GranularCoulomb).
    properties.latentHeatFusionJoulesPerKilogram = felsicSilicateLatentHeatFusionJoulesPerKilogram;
    properties.referenceDynamicViscosityPascalSeconds = 0.5;
    properties.basalDragCoefficient = 0.008;
    properties.grainSizeMeters = grainSizeMeters;
    return properties;
}

// Non-melting organic granular litter/bryophytes (Moss, Leaf; Salisbury & D'Aria 1992 emissivity 0.96).
constexpr MaterialProperties makeOrganicGranular(std::string_view displayName, std::uint32_t surfaceColorHex,
                                                 double surfaceRoughness, double densityKilogramsPerCubicMeter,
                                                 double frictionAngleDegrees, double cohesionKilopascals,
                                                 double porosityFraction, double hydraulicConductivityMetersPerSecond,
                                                 double thermalConductivityWattsPerMeterKelvin,
                                                 double specificHeatCapacityJoulesPerKilogramKelvin,
                                                 double grainSizeMeters) noexcept {
    MaterialProperties properties{};
    properties.displayName = displayName;
    properties.phase = MaterialPhase::Granular;
    properties.origin = MaterialOrigin::Organic;
    properties.rheologyModel = RheologyModel::GranularCoulomb;
    properties.drySurfaceColorHex = surfaceColorHex;
    properties.surfaceRoughness = surfaceRoughness;
    properties.thermalEmissivity = 0.96;
    properties.referenceDensityKilogramsPerCubicMeter = densityKilogramsPerCubicMeter;
    properties.thermalExpansionPerKelvin = 2.0e-5;
    properties.cohesionKilopascals = cohesionKilopascals;
    properties.frictionAngleDegrees = frictionAngleDegrees;
    properties.slidingFrictionCoefficient = 0.62;
    properties.loadCapacityKilograms = std::max(6.0, densityKilogramsPerCubicMeter * 0.015);
    properties.stableSlopeDegrees = frictionAngleDegrees;
    properties.porosityFraction = porosityFraction;
    properties.hydraulicConductivityMetersPerSecond = hydraulicConductivityMetersPerSecond;
    properties.referenceTemperatureKelvin = 285.0;
    properties.thermalConductivityWattsPerMeterKelvin = thermalConductivityWattsPerMeterKelvin;
    properties.specificHeatCapacityJoulesPerKilogramKelvin = specificHeatCapacityJoulesPerKilogramKelvin;
    properties.referenceDynamicViscosityPascalSeconds = 0.5;
    properties.basalDragCoefficient = 0.008;
    properties.grainSizeMeters = grainSizeMeters;
    return properties;
}

} // namespace derivean::simulation::material
