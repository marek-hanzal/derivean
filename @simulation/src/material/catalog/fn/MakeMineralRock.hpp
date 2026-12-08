#pragma once

#include "material/type/MaterialProperties.hpp"

#include <algorithm>

namespace derivean::simulation::material {

// Broadband TIR emissivity 0.94 (Salisbury & D'Aria 1992).
constexpr MaterialProperties makeCarbonateRock(
    std::string_view displayName,
    MaterialOrigin origin,
    std::uint32_t surfaceColorHex,
    double surfaceRoughness,
    double densityKilogramsPerCubicMeter,
    double compressiveStrengthMegapascals,
    double frictionAngleDegrees,
    double porosityFraction,
    double hydraulicConductivityMetersPerSecond,
    double thermalConductivityWattsPerMeterKelvin,
    double specificHeatCapacityJoulesPerKilogramKelvin,
    double solidusTemperatureKelvin,
    double liquidusTemperatureKelvin
) noexcept {
    MaterialProperties properties{};
    properties.displayName = displayName;
    properties.phase = MaterialPhase::Solid;
    properties.origin = origin;
    properties.rheologyModel = RheologyModel::RigidSolid;
    properties.drySurfaceColorHex = surfaceColorHex;
    properties.surfaceRoughness = surfaceRoughness;
    properties.thermalEmissivity = 0.94;
    properties.referenceDensityKilogramsPerCubicMeter = densityKilogramsPerCubicMeter;
    properties.thermalExpansionPerKelvin = 2.5e-5;
    properties.compressiveStrengthMegapascals = compressiveStrengthMegapascals;
    properties.cohesionKilopascals = compressiveStrengthMegapascals * 180.0;
    properties.frictionAngleDegrees = frictionAngleDegrees;
    properties.slidingFrictionCoefficient = 0.72;
    properties.loadCapacityKilograms = compressiveStrengthMegapascals * 1.6;
    properties.stableSlopeDegrees = std::min(75.0, frictionAngleDegrees + 12.0);
    properties.porosityFraction = porosityFraction;
    properties.hydraulicConductivityMetersPerSecond = hydraulicConductivityMetersPerSecond;
    properties.referenceTemperatureKelvin = 290.0;
    properties.thermalConductivityWattsPerMeterKelvin = thermalConductivityWattsPerMeterKelvin;
    properties.specificHeatCapacityJoulesPerKilogramKelvin = specificHeatCapacityJoulesPerKilogramKelvin;
    properties.solidusTemperatureKelvin = solidusTemperatureKelvin;
    properties.liquidusTemperatureKelvin = liquidusTemperatureKelvin;
    properties.latentHeatFusionJoulesPerKilogram = 3.6e5;
    properties.referenceDynamicViscosityPascalSeconds = 0.02;
    properties.surfaceTensionNewtonsPerMeter = 0.21;
    properties.basalDragCoefficient = 0.0025;
    return properties;
}

// Evaporite halite (NaCl) rock (Chase 1998 NIST-JANAF: T_fus = 1074 K, L_f = 481.8 kJ/kg;
// Janz 1988: molten ionic NaCl Newtonian viscosity ~1.0e-3 Pa*s, surface tension 0.114 N/m at 1074 K;
// Salisbury & D'Aria 1992: impure polycrystalline rock salt broadband TIR emissivity ~0.85).
constexpr MaterialProperties makeEvaporiteSaltRock() noexcept {
    MaterialProperties properties{};
    properties.displayName = "Rock Salt";
    properties.phase = MaterialPhase::Solid;
    properties.origin = MaterialOrigin::Sedimentary;
    properties.rheologyModel = RheologyModel::RigidSolid;
    properties.drySurfaceColorHex = 0xebe6dfU;
    properties.surfaceRoughness = 0.62;
    properties.thermalEmissivity = 0.85;
    properties.referenceDensityKilogramsPerCubicMeter = 2160.0;
    properties.thermalExpansionPerKelvin = 1.2e-4;
    properties.compressiveStrengthMegapascals = 28.0;
    properties.cohesionKilopascals = 28.0 * 180.0;
    properties.frictionAngleDegrees = 34.0;
    properties.slidingFrictionCoefficient = 0.65;
    properties.loadCapacityKilograms = 28.0 * 1.6;
    properties.stableSlopeDegrees = 46.0;
    properties.porosityFraction = 0.01;
    properties.hydraulicConductivityMetersPerSecond = 1.0e-12;
    properties.referenceTemperatureKelvin = 293.15;
    properties.thermalConductivityWattsPerMeterKelvin = 5.5;
    properties.specificHeatCapacityJoulesPerKilogramKelvin = 860.0;
    properties.solidusTemperatureKelvin = 1074.0;
    properties.liquidusTemperatureKelvin = 1080.0;
    properties.latentHeatFusionJoulesPerKilogram = 481800.0;
    properties.referenceDynamicViscosityPascalSeconds = 1.0e-3;
    properties.surfaceTensionNewtonsPerMeter = 0.114;
    properties.basalDragCoefficient = 0.0025;
    return properties;
}

// Ferrous oxide / metallic ore-bearing rocks (IronFormation, OreVein).
// Calibrated family estimate grounded in metallic iron / oxide fusion (Chase 1998: Fe L_f = 247 kJ/kg;
// BIF oxide-chert mixture ~270 kJ/kg), low-viscosity Newtonian liquid melt (~0.01 Pa*s), and
// iron-oxide-bearing rock broadband TIR emissivity ~0.88 (Salisbury & D'Aria 1992).
constexpr MaterialProperties makeFerrousOreRock(
    std::string_view displayName,
    MaterialOrigin origin,
    std::uint32_t surfaceColorHex,
    double surfaceRoughness,
    double densityKilogramsPerCubicMeter,
    double compressiveStrengthMegapascals,
    double frictionAngleDegrees,
    double hydraulicConductivityMetersPerSecond,
    double thermalConductivityWattsPerMeterKelvin,
    double specificHeatCapacityJoulesPerKilogramKelvin,
    double solidusTemperatureKelvin,
    double liquidusTemperatureKelvin
) noexcept {
    MaterialProperties properties{};
    properties.displayName = displayName;
    properties.phase = MaterialPhase::Solid;
    properties.origin = origin;
    properties.rheologyModel = RheologyModel::RigidSolid;
    properties.drySurfaceColorHex = surfaceColorHex;
    properties.surfaceRoughness = surfaceRoughness;
    properties.thermalEmissivity = 0.88;
    properties.referenceDensityKilogramsPerCubicMeter = densityKilogramsPerCubicMeter;
    properties.thermalExpansionPerKelvin = 3.0e-5;
    properties.compressiveStrengthMegapascals = compressiveStrengthMegapascals;
    properties.cohesionKilopascals = compressiveStrengthMegapascals * 180.0;
    properties.frictionAngleDegrees = frictionAngleDegrees;
    properties.slidingFrictionCoefficient = 0.75;
    properties.loadCapacityKilograms = compressiveStrengthMegapascals * 1.6;
    properties.stableSlopeDegrees = std::min(75.0, frictionAngleDegrees + 12.0);
    properties.porosityFraction = 0.02;
    properties.hydraulicConductivityMetersPerSecond = hydraulicConductivityMetersPerSecond;
    properties.referenceTemperatureKelvin = 290.0;
    properties.thermalConductivityWattsPerMeterKelvin = thermalConductivityWattsPerMeterKelvin;
    properties.specificHeatCapacityJoulesPerKilogramKelvin = specificHeatCapacityJoulesPerKilogramKelvin;
    properties.solidusTemperatureKelvin = solidusTemperatureKelvin;
    properties.liquidusTemperatureKelvin = liquidusTemperatureKelvin;
    properties.latentHeatFusionJoulesPerKilogram = 2.7e5;
    properties.referenceDynamicViscosityPascalSeconds = 0.01;
    properties.basalDragCoefficient = 0.0025;
    return properties;
}

// Non-melting organic solids (Timber, Coal): pyrolyze rather than melting reversibly, so

} // namespace derivean::simulation::material
