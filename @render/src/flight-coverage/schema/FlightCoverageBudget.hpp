#pragma once
#include <cstddef>
#include <cstdint>

namespace derivean::render {
struct FlightCoverageBudget {
    static constexpr std::uint32_t tileEdgePixels = 16;
    static constexpr std::uint32_t samplesPerAxis = 4;
    std::uint32_t atlasWidthPixels = 512;
    std::uint32_t atlasHeightPixels = 512;
    // One crop per touched cell. Visits cover strip traversal and region overlap.
    std::size_t maximumGridTiles = 65536;
    std::size_t maximumSourceTriangles = 65536;
    std::size_t maximumTileVisits = 262144;
    std::size_t maximumRegionDraws = 1024;
    std::size_t maximumTriangleDraws = 16384;
};
} // namespace derivean::render
