#pragma once

#include <array>
#include <cstdint>
#include <memory>
#include <vector>

namespace derivean::sim {

struct SphereChannels;
struct SphereDetailGrid;

// Geometric metres of felsic rock, basalt, felsic cover and basaltic cover.
// Negative values denote material removed relative to the regional column.
using LandformLayers = std::array<float, 4>;

struct SphereLandform {
    std::shared_ptr<const SphereDetailGrid> grid;
    std::shared_ptr<const SphereChannels> channels;
    std::vector<LandformLayers> relief;
    std::vector<uint8_t> active;
    double years{};
};

} // namespace derivean::sim
