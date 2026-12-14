#pragma once
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <SDL3/SDL_rect.h>
#include <array>
#include <cstdint>

namespace derivean::application::test::seededPlanet {
inline constexpr std::array<std::uint64_t, 2> seeds{42, 43};
inline constexpr int surfaceColumn = 248;
inline constexpr std::array fieldColumns{482, 716, 950};
inline constexpr int width = 211;
inline constexpr double metersPerPixel = 65'000;
inline constexpr double spanMeters = width * metersPerPixel;
inline constexpr world::Vector3Double towardCamera{-3, -4, 0};
inline constexpr world::Vector3Double right{0.8, -0.6, 0};
inline constexpr world::Vector3Double up{0, 0, 1};
// Opposite pixel centers in the plane through the origin normal to the camera.
inline constexpr std::array sites{SDL_Point{-48, -36}, SDL_Point{48, 36}};

inline world::Vector3Double onSection(SDL_Point offset) {
    return world::addVectors(world::scaleVector(right, offset.x * metersPerPixel),
                             world::scaleVector(up, -offset.y * metersPerPixel));
}

inline constexpr int centerRow(std::size_t index) {
    return 282 + 221 * static_cast<int>(index);
}

inline constexpr SDL_Rect viewport(int column, std::size_t index) {
    return {column - width / 2, centerRow(index) - width / 2, width, width};
}
} // namespace derivean::application::test::seededPlanet
