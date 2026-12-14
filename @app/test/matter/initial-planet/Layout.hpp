#pragma once
#include "section/schema/ThermalLighting.hpp"
#include <SDL3/SDL_rect.h>
#include <cstddef>

namespace derivean::application::test::initialPlanet {
// An opaque grey test surface. See docs/initial-rendering.md for the lighting and sensitivity check.
inline constexpr render::ThermalLighting lighting{0.5, 600000, {-1, 0, 0}, 100000};
inline constexpr int surfaceColumn = 170;
inline constexpr int nightColumn = 450;
inline constexpr int sectionColumn = 730;

inline constexpr int centerRow(std::size_t index) {
    return 285 + 352 * static_cast<int>(index);
}

inline constexpr SDL_Rect viewport(int column, std::size_t index) {
    return {column - 132, centerRow(index) - 132, 265, 265};
}

static_assert(viewport(surfaceColumn, 0).x + viewport(surfaceColumn, 0).w <= viewport(nightColumn, 0).x);
static_assert(viewport(nightColumn, 0).x + viewport(nightColumn, 0).w <= viewport(sectionColumn, 0).x);
} // namespace derivean::application::test::initialPlanet
