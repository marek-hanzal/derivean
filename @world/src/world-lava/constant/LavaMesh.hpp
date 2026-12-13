#pragma once

#include <cstddef>

namespace derivean::world {

// A source and successive rings in the moving frame of a material contact.
// The first station resolves the order of the exposed fracture length.
inline constexpr std::size_t lavaSectors = 8;
inline constexpr std::size_t lavaRings = 9;
inline constexpr std::size_t lavaStations = 1 + lavaRings * lavaSectors;
inline constexpr double firstLavaRadiusMeters = 32.;

} // namespace derivean::world
