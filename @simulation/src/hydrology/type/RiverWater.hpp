#pragma once

#include "geometry/type/Vec3.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::hydrology {

// Remaining annual runoff funding after the standing-water solve.
struct RiverFunding {
    std::vector<double> marineAllowanceM3;
    double availableM3{};
};

struct RiverBank {
    int32_t face{};
    uint8_t bankCorner{};
    double riseM{};
    double depthM{};
    double runM{};
    geometry::Vec3 flowAxis; // Unit normal of the directed reach, scaled by depth-averaged speed.
};

struct RiverReceipt {
    int32_t cell{};
    double priorMarineM3{};
};

struct RiverMarineRestore {
    int32_t cell{};
    double priorPoolLevel{};
    uint8_t priorOceanWet{};
};

struct RiverFreshRestore {
    int32_t cell{};
    double priorFreshM3{};
    double priorFreshLevel{};
};

struct RiverChannel {
    std::array<double, 2> uncutRiseM{};
    std::array<double, 2> wettedRunM{};
    double depthM{};
    geometry::Vec3 flowAxis;
};

struct RiverWater {
    std::vector<uint8_t> supported;   // Coarse vertices incident to a triangle with running water.
    std::vector<int32_t> coarseFaces; // Sparse bank ranges are indexed by their coarse triangle.
    std::vector<RiverBank> banks;
    std::vector<RiverChannel> channels; // By the index of the immutable material cut.
    std::vector<RiverReceipt> receipts;
    std::vector<RiverMarineRestore> marineRestores;
    std::vector<RiverFreshRestore> freshwaterRestores;
    double volumeM3{}; // Explicit liquid distinct from standing fresh and marine water.
    double priorSurfaceWater{};
    double priorSeaLevel{};
    double priorFreshwaterVolume{};
    int32_t priorMarineSourceCell{-1};
};

} // namespace derivean::hydrology
