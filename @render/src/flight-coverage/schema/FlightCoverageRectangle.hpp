#pragma once
#include "camera/schema/FlightViewport.hpp"
#include <cstddef>
#include <vector>

namespace derivean::render {
struct FlightCoverageRectangle {
    // Absolute top-left drawable coordinates. Atlas dimensions already include samplesPerAxis.
    engine::camera::FlightViewport drawable;
    engine::camera::FlightViewport atlas;
    // Replay these complete buffers in original order, scissored to atlas. No native overlap.
    std::vector<std::size_t> regionIndices;
    bool operator==(const FlightCoverageRectangle&) const = default;
};
} // namespace derivean::render
