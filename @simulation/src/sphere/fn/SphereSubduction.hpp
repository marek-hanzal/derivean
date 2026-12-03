#pragma once

#include "geometry/type/Vec3.hpp"

#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::sim {

struct SpherePlanet;

// Integrated tangential force (N) on the downgoing column at the start of the step.
geometry::Vec3 slabPullForceAt(const SpherePlanet& planet, std::size_t cell, std::span<const uint8_t> openedCells = {});

} // namespace derivean::sim
