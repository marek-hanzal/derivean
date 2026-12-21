#pragma once

#include "crustal-impacts/schema/PolarAftermathRingMetrics.hpp"

#include <array>
#include <cstddef>

namespace derivean::simulation::crustalImpacts {

// Compile-time-sized lookup table of polar aftermath ring metrics hoisted once per crater layer.
template <std::size_t ringCount> struct PolarAftermathLayerTable {
    double radialRingWidth = 0.0;
    double inverseRadialRingWidth = 0.0;
    std::array<PolarAftermathRingMetrics, ringCount> rings{};
};

} // namespace derivean::simulation::crustalImpacts
