#pragma once

#include "vector/schema/Vector3Double.hpp"

#include <cstdint>

namespace derivean::simulation::columnTectonics {

// Precomputed per-edge normal and Killing-invariant symmetric transform-shear geometry (eliminates 160 B
// VoronoiSphereEdge streaming and per-pass sqrt/cross/division inside visco-plastic Picard iterations).
struct StaticEdgeShearEntry {
    core::Vector3Double outwardTangentFromFirst{};
    core::Vector3Double outwardTangentFromSecond{};
    core::Vector3Double scaledEdgeTangentUnit{}; // edgeTangentUnit / (R * chordLength) [1/m]
    double inverseCenterDistanceMeters = 0.0;    // 1 / max(centerDistanceMeters, 1.0) [1/m]
    double inverseChordMidpointLength = 0.0;     // 1 / |r_1 + r_2| [dimensionless]
    // Precomputed projection weights in each endpoint's (East, North) frame for exact along-edge derivative d(v_n)/dt:
    //   d(v_n)/dt = a_E * a_N * (G_NN - G_EE) + a_E^2 * G_EN - a_N^2 * G_NE
    // where a = (a_E, a_N) is the unit edge normal pointing 1 -> 2. Under rigid rotation (G_EN = -w, G_NE = +w),
    // d(v_n)/dt == -(a_E^2 + a_N^2) * w == -w identically, guaranteeing exact Killing invariance on S^2.
    double firstNormalEastSquared = 0.0;
    double firstNormalNorthSquared = 0.0;
    double firstNormalCrossProduct = 0.0;
    double secondNormalEastSquared = 0.0;
    double secondNormalNorthSquared = 0.0;
    double secondNormalCrossProduct = 0.0;
    std::uint32_t firstCellIndex = 0U;
    std::uint32_t secondCellIndex = 0U;
    std::uint8_t isValid = 0U;
};

} // namespace derivean::simulation::columnTectonics
