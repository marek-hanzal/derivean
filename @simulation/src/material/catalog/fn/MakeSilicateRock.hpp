#pragma once

#include "material/type/MaterialProperties.hpp"
#include "material/catalog/constant/ReferencePhaseProperties.hpp"
#include "material/catalog/type/SilicateMeltVogelFulcherParameters.hpp"

#include <algorithm>

namespace derivean::simulation::material {

// Silicate igneous rock family (Schon 2015 petrophysics at ~290 K, 101.325 kPa; Salisbury & D'Aria 1992
// TIR emissivity; Giordano et al. 2008 Table 1 VFT melt parameters; Walker & Mullins 1981 melt tension).
constexpr MaterialProperties makeSilicateIgneousRock(
    std::string_view displayName,
    std::uint32_t surfaceColorHex,
    double surfaceRoughness,
    double thermalEmissivity,
    double densityKilogramsPerCubicMeter,
    double compressiveStrengthMegapascals,
    double frictionAngleDegrees,
    double thermalConductivityWattsPerMeterKelvin,
    double specificHeatCapacityJoulesPerKilogramKelvin,
    double solidusTemperatureKelvin,
    double liquidusTemperatureKelvin,
    double latentHeatFusionJoulesPerKilogram,
    SilicateMeltVogelFulcherParameters vogelFulcherParameters
) noexcept {
    MaterialProperties properties{};
    properties.displayName = displayName;
    properties.phase = MaterialPhase::Solid;
    properties.origin = MaterialOrigin::Igneous;
    properties.rheologyModel = RheologyModel::RigidSolid;
    properties.drySurfaceColorHex = surfaceColorHex;
    properties.surfaceRoughness = surfaceRoughness;
    properties.thermalEmissivity = thermalEmissivity;
    properties.referenceDensityKilogramsPerCubicMeter = densityKilogramsPerCubicMeter;
    properties.thermalExpansionPerKelvin = 3.0e-5;
    properties.compressiveStrengthMegapascals = compressiveStrengthMegapascals;
    properties.cohesionKilopascals = compressiveStrengthMegapascals * 180.0;
    properties.frictionAngleDegrees = frictionAngleDegrees;
    properties.slidingFrictionCoefficient = 0.78;
    properties.loadCapacityKilograms = compressiveStrengthMegapascals * 1.6;
    properties.stableSlopeDegrees = std::min(75.0, frictionAngleDegrees + 12.0);
    properties.porosityFraction = 0.01;
    properties.hydraulicConductivityMetersPerSecond = 1.0e-9;
    properties.referenceTemperatureKelvin = 290.0;
    properties.thermalConductivityWattsPerMeterKelvin = thermalConductivityWattsPerMeterKelvin;
    properties.specificHeatCapacityJoulesPerKilogramKelvin = specificHeatCapacityJoulesPerKilogramKelvin;
    properties.solidusTemperatureKelvin = solidusTemperatureKelvin;
    properties.liquidusTemperatureKelvin = liquidusTemperatureKelvin;
    properties.latentHeatFusionJoulesPerKilogram = latentHeatFusionJoulesPerKilogram;
    properties.vogelFulcherConstantA = vogelFulcherParameters.constantA;
    properties.vogelFulcherConstantB = vogelFulcherParameters.constantB;
    properties.vogelFulcherConstantC = vogelFulcherParameters.constantC;
    properties.surfaceTensionNewtonsPerMeter = silicateMeltSurfaceTensionNewtonsPerMeter;
    properties.basalDragCoefficient = 0.0025;
    return properties;
}

// Silicate sedimentary, metamorphic, and pyroclastic crustal rocks with explicit VFT melt family proxy
// and explicit emissivity/fusion enthalpy (never silently inheriting a single default rock template).
constexpr MaterialProperties makeSilicateCrustalRock(
    std::string_view displayName,
    MaterialOrigin origin,
    std::uint32_t surfaceColorHex,
    double surfaceRoughness,
    double thermalEmissivity,
    double densityKilogramsPerCubicMeter,
    double compressiveStrengthMegapascals,
    double frictionAngleDegrees,
    double porosityFraction,
    double hydraulicConductivityMetersPerSecond,
    double thermalConductivityWattsPerMeterKelvin,
    double specificHeatCapacityJoulesPerKilogramKelvin,
    double solidusTemperatureKelvin,
    double liquidusTemperatureKelvin,
    double latentHeatFusionJoulesPerKilogram,
    SilicateMeltVogelFulcherParameters vogelFulcherParameters
) noexcept {
    MaterialProperties properties = makeSilicateIgneousRock(
        displayName,
        surfaceColorHex,
        surfaceRoughness,
        thermalEmissivity,
        densityKilogramsPerCubicMeter,
        compressiveStrengthMegapascals,
        frictionAngleDegrees,
        thermalConductivityWattsPerMeterKelvin,
        specificHeatCapacityJoulesPerKilogramKelvin,
        solidusTemperatureKelvin,
        liquidusTemperatureKelvin,
        latentHeatFusionJoulesPerKilogram,
        vogelFulcherParameters
    );
    properties.origin = origin;
    properties.porosityFraction = porosityFraction;
    properties.hydraulicConductivityMetersPerSecond = hydraulicConductivityMetersPerSecond;
    return properties;
}

// Carbonate rock family (CaCO3: Chalk, Limestone, Marble, Travertine).
// At 101.325 kPa CaCO3 thermally decarbonates (~1170 K); high-pressure congruent calcite fusion
// (~1500-1800 K, L_f ~ 360 kJ/kg, Irving & Wyllie 1975) produces an ionic low-viscosity Newtonian
// carbonate liquid (~0.02 Pa*s, Dobson et al. 1996) rather than a polymerized silicate VFT melt.

} // namespace derivean::simulation::material
