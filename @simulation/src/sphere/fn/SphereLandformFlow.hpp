#pragma once

#include "sphere/type/SphereLandform.hpp"

#include <span>

namespace derivean::sim {

class Workers;
struct SphereDetailGrid;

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

std::vector<LandformFlow> routeLandformRunoff(const SphereDetailGrid& grid,
                                            std::span<const LandformColumn> column,
                                            std::span<const LandformLayers> advected,
                                            Workers* workers);

} // namespace derivean::sim
