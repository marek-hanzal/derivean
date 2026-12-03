#pragma once

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::planet {
struct Planet;
} // namespace derivean::planet

namespace derivean::sim {
struct LakeBasin {
    std::vector<int32_t> floor;
    double spill{};
    double inflow{};   // m³/yr arriving across the drainage graph
    double retained{}; // m³ from the previous bed, including upstream drainage
};

struct LakeRelease {
    double overflow{}; // m³/yr averaged over this interval
    double drainage{}; // m³ displaced by a change in basin capacity
};

struct LakeWater {
    std::span<const double> runoff;
    std::span<const double> inflow;
    std::span<const double> retained;
    std::span<const int32_t> basinOf;
    std::span<int32_t> pondOf;
};

// Advance the terraces with annual rain and evaporation held constant over the step.
LakeRelease advanceSphereLake(planet::Planet&, LakeBasin&, const LakeWater&,
                              double dtYears, double& marineTransferM3, bool settling);

// Equilibrate the committed liquid with changed bed geometry without rain or elapsed time.
void settleSphereLakes(planet::Planet&);

} // namespace derivean::sim
