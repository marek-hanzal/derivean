#pragma once

#include <array>
#include <cstdint>

namespace derivean::application::test {

struct alignas(16) GeometryProbeResult {
    std::array<float, 4> directionHigh;
    std::array<float, 4> directionLow;
    std::array<float, 4> metric;
    std::array<float, 4> secondLengthAndTransport;
    std::array<float, 4> firstTangent;
    std::array<float, 4> secondTangent;
    std::array<float, 4> edgeNormal;
    std::array<float, 4> transportSecondRow;
    std::array<std::uint32_t, 4> cellIndices;
};

static_assert(sizeof(GeometryProbeResult) == 144);

} // namespace derivean::application::test
