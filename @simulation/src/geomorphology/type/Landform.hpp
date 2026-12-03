#pragma once

#include <array>
#include <cstdint>
#include <memory>
#include <vector>

namespace derivean::grid { struct DetailGrid; }
namespace derivean::hydrology { struct Channels; }

namespace derivean::geomorphology {

// Geometric metres of felsic rock, basalt, felsic cover and basaltic cover.
// Negative values denote material removed relative to the regional column.
using LandformLayers = std::array<float, 4>;

struct Landform {
    std::shared_ptr<const grid::DetailGrid> grid;
    std::shared_ptr<const hydrology::Channels> channels;
    std::vector<LandformLayers> relief;
    std::vector<uint8_t> active;
    double years{};
};

} // namespace derivean::geomorphology
