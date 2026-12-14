#pragma once
#include <array>

namespace derivean::render {
struct alignas(16) FlightPassCamera {
    std::array<float, 4> originFromEyeAndEdge;
    std::array<float, 4> horizontalAndDepthSlope;
    std::array<float, 4> verticalAndDepthOffset;
    std::array<float, 4> forward;
};

static_assert(sizeof(FlightPassCamera) == 64);
} // namespace derivean::render
