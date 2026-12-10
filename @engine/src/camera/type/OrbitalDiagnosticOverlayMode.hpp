#pragma once

#include <cstdint>

namespace derivean::engine::camera {

// Map overlay modes for the planetary globe and equirectangular map.
enum class OrbitalDiagnosticOverlayMode : std::uint32_t {
    NaturalSurface = 0U,
    ThermalState = 2U,
    CoolingRelief = 10U,
    LidLoad = 11U,
};

} // namespace derivean::engine::camera
