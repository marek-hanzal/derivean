#pragma once
#include "camera/schema/FlightView.hpp"
#include "voxel-render/schema/FlightTerrain.hpp"

namespace derivean::render {
// Choose the representation before publishing either the frame or its pick data.
// Width and height describe the complete drawable, including pixels outside the viewport.
[[nodiscard]] std::shared_ptr<const FlightTerrain> fitFlightTerrain(const std::shared_ptr<const FlightTerrain>& terrain,
                                                                    const engine::camera::FlightView& view,
                                                                    unsigned width, unsigned height);
} // namespace derivean::render
