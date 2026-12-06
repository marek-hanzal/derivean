#pragma once

#include <cstdint>

namespace derivean::engine::camera {

enum class DiagnosticRenderMode : std::uint8_t {
    PhysicalBlackbody = 0,
    ElevationHeatmap = 1,
    TemperatureHeatmap = 2,
    FlowSpeedHeatmap = 3,
};

} // namespace derivean::engine::camera
