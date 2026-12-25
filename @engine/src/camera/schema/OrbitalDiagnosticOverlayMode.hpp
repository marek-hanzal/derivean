#pragma once

#include <cstdint>

namespace derivean::engine::camera {

enum class OrbitalDiagnosticOverlayMode : std::uint8_t {
    NaturalSurface = 0,
    Temperature = 1,
    IronFraction = 2,
    Pressure = 3,
    Density = 4,
    LiquidFraction = 5,
    Gravity = 6,
    Elevation = 7,
    CrustalMotion = 8,
    CrustalStrain = 9,
    HeatFlux = 10,
    LowerCrustBasalt = 11,
    UpperCrustFelsic = 12,
    ThermalLithosphere = 13,
    PlasticDamage = 14,
    CratonicKeel = 15,
    SlabPull = 16,
    MantleFlow = 17,
    WaterDepth = 18,
    SeaIce = 19,
    Precipitation = 20,
    Aridity = 21,
    SedimentCover = 22,
    VolcanicEdifices = 23,
    GlacialErosion = 24,
    SoilThickness = 25,
    VegetationBiomass = 26,
    BiogenicCarbonate = 27,
};

} // namespace derivean::engine::camera
