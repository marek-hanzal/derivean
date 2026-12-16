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
};

} // namespace derivean::engine::camera
