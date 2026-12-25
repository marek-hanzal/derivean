#pragma once

#include "vector/schema/Vector3Double.hpp"

#include <cstdint>

namespace derivean::simulation::columnTectonics {

// Precomputed per-edge normal and Killing-invariant transform-shear geometry (eliminates 160 B VoronoiSphereEdge
// streaming and per-pass sqrt/cross/division inside visco-plastic Picard iterations).
struct StaticEdgeShearEntry {
    core::Vector3Double outwardTangentFromFirst{};
    core::Vector3Double outwardTangentFromSecond{};
    core::Vector3Double scaledEdgeTangentUnit{}; // edgeTangentUnit / (R * chordLength) [1/m]
    double inverseCenterDistanceMeters = 0.0;    // 1 / max(centerDistanceMeters, 1.0) [1/m]
    double inverseChordMidpointLength = 0.0;     // 1 / |r_1 + r_2| [dimensionless]
    std::uint32_t firstCellIndex = 0U;
    std::uint32_t secondCellIndex = 0U;
    std::uint8_t isValid = 0U;
};

} // namespace derivean::simulation::columnTectonics
