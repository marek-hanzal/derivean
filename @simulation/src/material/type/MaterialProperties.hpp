#pragma once

#include "material/type/MaterialOrigin.hpp"
#include "material/type/MaterialPhase.hpp"
#include "material/type/RheologyModel.hpp"
#include "material/type/WeatheringProducts.hpp"

#include <cstdint>
#include <string_view>

namespace derivean::simulation::material {

// Unified physical, mechanical, hydrological, thermodynamic, rheological, and optical properties
// owned exclusively by @simulation and projected into GPU StructuredBuffers for continuum compute & rendering.
struct MaterialProperties {
    std::string_view displayName;
    MaterialPhase phase = MaterialPhase::Solid;
    MaterialOrigin origin = MaterialOrigin::Void;
    RheologyModel rheologyModel = RheologyModel::RigidSolid;

    // Surface optics. The reference index of 1.5 preserves 4% normal-incidence reflectance
    // for the rock shading reference and for materials without a specific optical index.
    std::uint32_t drySurfaceColorHex = 0x808080U;
    double surfaceRoughness = 0.85;
    double thermalEmissivity = 0.92;
    double transparencyFactor = 0.0;
    double refractiveIndexRelativeToAir = 1.5;

    // Bulk mechanics & granular friction (Schon 2015; Savage & Hutter 1989).
    double referenceDensityKilogramsPerCubicMeter = 2700.0;
    double thermalExpansionPerKelvin = 3.0e-5;
    double compressiveStrengthMegapascals = 0.0;
    double cohesionKilopascals = 0.0;
    double frictionAngleDegrees = 32.0;
    double slidingFrictionCoefficient = 0.6;
    double loadCapacityKilograms = 0.0;
    double stableSlopeDegrees = 32.0;

    // Hydrology & pore storage.
    double porosityFraction = 0.0;
    double hydraulicConductivityMetersPerSecond = 0.0;

    // Thermodynamics & phase transitions (zero-initialized by default so non-melting or
    // non-silicate entries never silently inherit silicate rock melting or VFT parameters).
    double referenceTemperatureKelvin = 290.0;
    double thermalConductivityWattsPerMeterKelvin = 2.0;
    double specificHeatCapacityJoulesPerKilogramKelvin = 900.0;
    double solidusTemperatureKelvin = 0.0;
    double liquidusTemperatureKelvin = 0.0;
    double latentHeatFusionJoulesPerKilogram = 0.0;

    // Continuum rheology (Newtonian / VFT Giordano et al. 2008 / Granular Coulomb).
    // Only silicate melts populate non-zero Vogel-Fulcher-Tammann (A, B, C) parameters.
    double referenceDynamicViscosityPascalSeconds = 1.0e-3;
    double vogelFulcherConstantA = 0.0;
    double vogelFulcherConstantB = 0.0;
    double vogelFulcherConstantC = 0.0;
    double surfaceTensionNewtonsPerMeter = 0.0;
    double basalDragCoefficient = 0.0025;

    // Geomorphology & surface weathering.
    double erodibilityCoefficient = 0.0;
    double grainSizeMeters = 0.0;
    WeatheringProducts weatheringProducts{};
};

} // namespace derivean::simulation::material
