#pragma once

#include <cstdint>

namespace derivean::engine::surfaceInspection {

// How the inspected surface point is selected.
enum class SurfaceInspectionTargetKind : std::uint8_t {
    ScreenRay = 0U,
    WorldRay = 1U,
    GeographicPoint = 2U,
};

} // namespace derivean::engine::surfaceInspection
