#pragma once

#include <array>

namespace derivean::engine::terrainArchetypes::detail {

struct SedimentaryCyclePartitionRow {
    double coarseShare = 0.0;
    double fineShare = 0.0;
    double carbonateShare = 0.0;
    double evaporiteShare = 0.0;
    double porosityBias = 0.0;
    float unconformitySharpness = 0.65f;
    float oxidationTintWeight = 0.0f;
};

// Eight alternating competent cliff-former and weak recessed slope-former transgressive-regressive depositional cycles
// (Miall 1996; Selby 1993; docs/credits.md). Column sums for each constituent equal 1.0 so total constituent mass and
// stratigraphic thickness are conserved identically while generating 6-10 uneven physical horizons.
inline constexpr std::array<SedimentaryCyclePartitionRow, 8U> mixedSedimentaryCyclePartitions{{
    {0.14, 0.03, 0.34, 0.25, -0.04, 0.85f, 0.05f},
    {0.04, 0.14, 0.02, 0.30, 0.10, 0.55f, 0.35f},
    {0.22, 0.04, 0.06, 0.05, -0.03, 0.82f, 0.78f},
    {0.05, 0.18, 0.02, 0.15, 0.12, 0.55f, 0.55f},
    {0.22, 0.04, 0.12, 0.05, -0.03, 0.84f, 0.85f},
    {0.05, 0.17, 0.02, 0.10, 0.12, 0.60f, 0.45f},
    {0.22, 0.05, 0.40, 0.05, -0.06, 0.90f, 0.72f},
    {0.06, 0.35, 0.02, 0.05, 0.14, 0.92f, 0.22f},
}};

// Five alternating competent coarse-clastic sandstone caprock beds and thin weak fine-clastic basal undercut horizons
// for coarse-sandstone-dominated columns (conserves exact coarse, fine, carbonate, and evaporite thickness).
inline constexpr std::array<SedimentaryCyclePartitionRow, 5U> coarseClasticDominatedCyclePartitions{{
    {0.34, 0.04, 0.50, 0.30, -0.05, 0.86f, 0.18f},
    {0.05, 0.24, 0.10, 0.20, 0.12, 0.72f, 0.45f},
    {0.38, 0.06, 0.25, 0.15, -0.04, 0.88f, 0.32f},
    {0.04, 0.54, 0.05, 0.25, 0.16, 0.88f, 0.28f},
    {0.19, 0.12, 0.10, 0.10, 0.00, 0.90f, 0.20f},
}};

// Five alternating dense resistant carbonate rimstone ledges and porous recessed marl/calcite interbeds for thick
// carbonate-dominated platforms (Plummer & Busenberg 1982; Selby 1993; conserves exact constituent thicknesses).
inline constexpr std::array<SedimentaryCyclePartitionRow, 5U> carbonateDominatedCyclePartitions{{
    {0.26, 0.04, 0.26, 0.10, -0.06, 0.86f, 0.04f},
    {0.06, 0.42, 0.14, 0.40, 0.14, 0.62f, 0.12f},
    {0.30, 0.06, 0.24, 0.10, -0.05, 0.88f, 0.05f},
    {0.08, 0.40, 0.14, 0.30, 0.15, 0.64f, 0.10f},
    {0.30, 0.08, 0.22, 0.10, -0.04, 0.90f, 0.04f},
}};

} // namespace derivean::engine::terrainArchetypes::detail
