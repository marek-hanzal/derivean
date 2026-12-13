#pragma once

#include <cstdint>

namespace derivean::engine::camera {

enum class OrbitalDiagnosticOverlayMode : std::uint32_t {
    NaturalSurface = 0U,
    CellArea = 1U,
    SolarIrradiance = 2U,
    SolarEnergy = 3U,
    MagmaTemperature = 4U,
    MeltFraction = 5U,
    MagmaBuoyancy = 6U,
    CellVolume = 7U,
    SpecificEnthalpy = 8U,
    SurfaceContactTemperature = 9U,
    SilicateVapor = 10U,
};

} // namespace derivean::engine::camera
