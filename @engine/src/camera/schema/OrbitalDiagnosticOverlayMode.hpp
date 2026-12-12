#pragma once

#include <cstdint>

namespace derivean::engine::camera {

enum class OrbitalDiagnosticOverlayMode : std::uint32_t {
    NaturalSurface = 0U,
    CellArea = 1U,
    SolarIrradiance = 2U,
};

} // namespace derivean::engine::camera
