#pragma once
#include "section/schema/OrthographicView.hpp"
#include "section/schema/ThermalLighting.hpp"

namespace derivean::application::test {
inline constexpr render::ThermalLighting sampleLighting{0.37, 400, {0, -1, 1}, 400};
inline constexpr render::OrthographicView obliqueView{{0.5, 0.5, 0.5}, {1, -2, 0.7}, {0, 0, 1}, 1.6, 2};
inline constexpr render::OrthographicView overheadView{{0.5, 0.5, 0.5}, {0, 0, 1}, {0, 1, 0}, 1, 2};

void checkThermalProjection();
} // namespace derivean::application::test
