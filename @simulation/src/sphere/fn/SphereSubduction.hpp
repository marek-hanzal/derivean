#pragma once

#include "geometry/type/Vec3.hpp"

#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::planet {
struct Planet;
} // namespace derivean::planet

namespace derivean::sim {
// Integrated tangential force (N) on the downgoing column at the start of the step.
geometry::Vec3 slabPullForceAt(const planet::Planet& planet, std::size_t cell, std::span<const uint8_t> openedCells = {});

} // namespace derivean::sim
