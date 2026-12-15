#pragma once
#include "camera/schema/FlightView.hpp"
#include "voxel-render/schema/FlightRegion.hpp"

namespace derivean::render {
// Maximum fan for a triangle clipped against six planes.
inline constexpr std::size_t maximumClippedTriangles = 7;

[[nodiscard]] bool requiresEyeCoordinates(const engine::camera::FlightView& view,
                                          const engine::terrainDetail::Region& region);
[[nodiscard]] std::vector<FlightTriangle> clipFlightRegion(const engine::camera::FlightView& view,
                                                           const FlightRegion& region);
} // namespace derivean::render
