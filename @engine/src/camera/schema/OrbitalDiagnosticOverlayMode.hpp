#pragma once

#include <cstdint>

namespace derivean::engine::camera {

// Map overlay modes for the planetary globe and equirectangular map.
enum class OrbitalDiagnosticOverlayMode : std::uint32_t {
    NaturalSurface = 0U,
    ThermalState = 2U,
    GeothermalHeatFlux = 12U,
    MantlePotentialTemperature = 13U,
    MantleConvection = 14U,
    TectonicPlates = 15U,
    LithosphereStress = 16U,
    CrustType = 17U,
    CrustThickness = 18U,
    CrustAge = 19U,
    CrustTemperature = 20U,
    CrustRadiogenicHeat = 21U,
    Elevation = 22U,
    MohoDepth = 23U,
};

} // namespace derivean::engine::camera
