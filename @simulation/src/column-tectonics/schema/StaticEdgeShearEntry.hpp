#pragma once

#include "vector/schema/Vector3Double.hpp"

#include <cstdint>

namespace derivean::simulation::columnTectonics {

// Precomputed per-edge Killing-invariant transform-shear geometry (eliminates 3 sqrt + cross product per edge/pass).
struct StaticEdgeShearEntry {
    core::Vector3Double scaledEdgeTangentUnit{}; // edgeTangentUnit / (R * chordLength) [1/m]
    double inverseChordMidpointLength = 0.0;     // 1 / |r_1 + r_2| [dimensionless]
    std::uint8_t isValid = 0U;
};

} // namespace derivean::simulation::columnTectonics
