#pragma once

#include "geometry/type/Vec3.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::channels {

struct Channel {
    std::array<geometry::Vec3, 4> rim; // unit ECEF: upstream, downstream, left bank, right bank
    std::array<double, 2> fraction{};  // transverse half-width divided by each bank run
    std::array<double, 4> depthM{};    // signed-profile amplitudes for the four fine material layers

    bool operator==(const Channel& other) const {
        if (fraction != other.fraction || depthM != other.depthM) return false;
        for (size_t i = 0; i < rim.size(); ++i)
            if (rim[i].x != other.rim[i].x || rim[i].y != other.rim[i].y || rim[i].z != other.rim[i].z)
                return false;
        return true;
    }
};

struct Channels {
    std::vector<Channel> cuts;
    std::vector<uint32_t> faceOffsets;  // sparse channel lists for the coarse primal triangles
    std::vector<uint32_t> faceIndices;
    std::vector<uint8_t> supported;     // every corner of an indexed coarse triangle
    std::vector<double> widthM;         // derived transverse resolution for the signed geometry
    std::vector<std::array<double, 4>> cutBulkM3; // per-cut bulk rock volume removed per layer (m^3)
    std::vector<uint32_t> ownerOffsets; // CSR of cuts owned by each coarse cell (matching channelCutBulkByOwner)
    std::vector<uint32_t> ownerIndices;
};

} // namespace derivean::channels
