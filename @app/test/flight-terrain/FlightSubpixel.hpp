#pragma once
#include "flight-terrain/FlightControls.hpp"

namespace derivean::application::test::flightTerrain {
inline constexpr render::VoxelLighting emissionOnly{0, {0, -1, 0}, 10000};
void checkSubpixel(GraphicsDevice& graphics);
} // namespace derivean::application::test::flightTerrain
