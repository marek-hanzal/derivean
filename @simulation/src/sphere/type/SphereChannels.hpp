#pragma once

#include "geometry/type/Vec3.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::sim {

struct SphereChannel {
    std::array<Vec3, 4> rim;           // unit ECEF: upstream, downstream, left bank, right bank
    std::array<double, 2> fraction{};  // transverse half-width divided by each bank run
    std::array<double, 4> depthM{};    // signed-profile amplitudes for the four fine material layers
};

struct SphereChannels {
    std::vector<SphereChannel> cuts;
    std::vector<uint32_t> faceOffsets; // sparse channel lists for the coarse primal triangles
    std::vector<uint32_t> faceIndices;
    std::vector<uint8_t> supported;    // every corner of an indexed coarse triangle
    std::vector<double> widthM;        // derived transverse resolution for the signed geometry
};

} // namespace derivean::sim
