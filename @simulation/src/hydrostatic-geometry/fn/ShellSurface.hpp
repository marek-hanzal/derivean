#pragma once
#include "world-vector/schema/Vector3Double.hpp"
#include <array>
#include <cstddef>
#include <vector>

namespace derivean::simulation::hydrostatic {
using ShellFace = std::array<world::Vector3Double, 3>;

[[nodiscard]] std::vector<ShellFace> unitShellSurface(unsigned surfaceRefinements);
} // namespace derivean::simulation::hydrostatic
