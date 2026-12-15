#pragma once
#include "camera/schema/FlightView.hpp"
#include "voxel-render/schema/FlightRegion.hpp"

namespace derivean::render {
// A clipped corner can produce two crossings in place of itself. Rounded signs
// can alternate, so the largest increase is half the input, even on one plane.
inline constexpr std::size_t maximumClippedTriangles = [] {
    std::size_t corners = 3;
    for (unsigned plane = 0; plane < 6; ++plane) {
        corners += corners / 2;
    }
    return corners - 2;
}();

[[nodiscard]] bool requiresEyeCoordinates(const engine::camera::FlightView& view,
                                          const engine::terrainDetail::Region& region);
[[nodiscard]] std::vector<FlightTriangle> clipFlightRegion(const engine::camera::FlightView& view,
                                                           const FlightRegion& region);
} // namespace derivean::render
