#pragma once

#include "geometry/type/Vec3.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::sim {

// Remaining annual runoff funding after the standing-water solve.
struct SphereRiverFunding {
    std::vector<double> marineAllowanceM3;
    double availableM3{};
};

struct SphereRiverBank {
    int32_t face{};
    uint8_t bankCorner{};
    double riseM{};
    double depthM{};
    double runM{};
    geometry::Vec3 flowAxis; // Unit normal of the directed reach, scaled by depth-averaged speed.
};

struct SphereRiverReceipt {
    int32_t cell{};
    double priorMarineM3{};
};

struct SphereRiverMarineRestore {
    int32_t cell{};
    double priorPoolLevel{};
    uint8_t priorOceanWet{};
};

struct SphereRiverFreshRestore {
    int32_t cell{};
    double priorFreshM3{};
    double priorFreshLevel{};
};

struct SphereRiverChannel {
    std::array<double, 2> uncutRiseM{};
    std::array<double, 2> wettedRunM{};
    double depthM{};
    geometry::Vec3 flowAxis;
};

struct SphereRiverWater {
    std::vector<uint8_t> supported;   // Coarse vertices incident to a triangle with running water.
    std::vector<int32_t> coarseFaces; // Sparse bank ranges are indexed by their coarse triangle.
    std::vector<SphereRiverBank> banks;
    std::vector<SphereRiverChannel> channels; // By the index of the immutable material cut.
    std::vector<SphereRiverReceipt> receipts;
    std::vector<SphereRiverMarineRestore> marineRestores;
    std::vector<SphereRiverFreshRestore> freshwaterRestores;
    double volumeM3{}; // Explicit liquid distinct from standing fresh and marine water.
    double priorSurfaceWater{};
    double priorSeaLevel{};
    double priorFreshwaterVolume{};
    int32_t priorMarineSourceCell{-1};
};

} // namespace derivean::sim
