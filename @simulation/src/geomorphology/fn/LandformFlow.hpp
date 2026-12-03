#pragma once

#include "geomorphology/type/Landform.hpp"

#include <span>

namespace derivean::planet {
struct Planet;
} // namespace derivean::planet

namespace derivean::core { class Workers; }
namespace derivean::grid { struct DetailGrid; }

namespace derivean::geomorphology {

struct LandformColumn {
    LandformLayers base{};
    float ground{};
    float runoff{};
    float head{};
    float dryOrWetMargin{}; // Positive in air and negative beneath a verified standing head.
    bool stableBasin{};
    bool submerged{};
    bool solid{};
};

struct LandformFlow {
    float rockCut{}, coverCut{}, deposit{};
};

struct LandformDrain {
    int32_t downstream{-1};
    int32_t outlet{-1}; // Fine vertex in a verified standing-water body (ocean or endorheic lake).
    double dischargeM3Yr{};
};

struct LandformDrainage {
    std::vector<float> elevation;
    std::vector<LandformDrain> reach;
};

std::vector<LandformFlow> routeLandformRunoff(const grid::DetailGrid& grid,
                                              std::span<const LandformColumn> column,
                                              std::span<const LandformLayers> advected,
                                              core::Workers* workers,
                                              LandformDrainage* drainageOut = nullptr);

std::vector<LandformColumn> readRiverTerrain(const planet::Planet& planet, core::Workers* workers);

LandformDrainage routeLandformChannels(const grid::DetailGrid& grid, std::span<const LandformColumn> column,
                                       std::span<const LandformLayers> relief, core::Workers* workers);

} // namespace derivean::geomorphology
