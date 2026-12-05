#pragma once

#include "grid/fn/IcoGrid.hpp"
#include "landform/fn/LandformFlow.hpp"
#include "ocean/fn/Marine.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <span>

namespace derivean::grid { struct DetailGrid; }

namespace derivean::landform {

// Single-owner still-water and primary-ocean connectedness predicate shared by
// LandformColumns, LandformCoastline, and TerrainColumn so coastal projection
// and terrain queries evaluate identical wet domains.
struct MarineStillWater {
    double stillLevel{ocean::DryWaterLevel};
    double wetShare{};
    bool marinePool{};
    bool oceanConnected{};
};

inline MarineStillWater evaluateMarineStillWater(const ocean::OceanState& ocean,
                                                 const hydrology::HydrologyState& hydrology,
                                                 const grid::TriangleSample& tri) {
    const int dom = int(std::max_element(tri.w.begin(), tri.w.end()) - tri.w.begin());
    const int cell = tri.v[size_t(dom)];
    const bool hasPools = !ocean.marinePoolLevel.empty();
    const double pool = hasPools ? ocean.marinePoolLevel[size_t(cell)] : ocean::DryWaterLevel;
    const bool marine = pool != ocean::DryWaterLevel;
    const auto stillWaterAt = [&](int index) {
        if (marine) return ocean.marinePoolLevel[size_t(index)];
        return hydrology.freshwaterLevel.empty() ? ocean::DryWaterLevel : double(hydrology.freshwaterLevel[size_t(index)]);
    };
    const double level = stillWaterAt(cell);
    double wetShare = 0.0;
    if (level != ocean::DryWaterLevel)
        for (int k = 0; k < 3; ++k) if (stillWaterAt(tri.v[size_t(k)]) == level) wetShare += tri.w[size_t(k)];
    const bool hasSea = ocean.surfaceWater > 0.0 && ocean.seaLevel != ocean::DryWaterLevel;
    const bool oceanConnected = hasSea && wetShare <= 0.5
        && (ocean.oceanMask.empty() || grid::sampleField(ocean.oceanMask, tri) > ocean::OceanMaskCutoff);
    return {level, wetShare, marine && wetShare > 0.5, oceanConnected};
}

inline bool isMarineWetVertex(const LandformColumn& col, double elevationM, double seaLevel) {
    return col.oceanConnected && elevationM < seaLevel;
}

// Exact sub-cell volumetric marine water integral V_water(H) = sum_v A_v * max(0, H - (z_0(v) + r(v)))
// restricted to ocean-connected vertices matching TerrainColumn::oceanConnected.
double volumetricMarineWaterM3(const grid::DetailGrid& detail,
                               std::span<const int32_t> vertices,
                               std::span<const LandformColumn> columns,
                               std::span<const LandformLayers> relief,
                               double seaLevel);

// Verifies that every ocean-connected submerged vertex in `vertices` (z < seaLevel) connects through
// submerged fine neighbors to a pre-existing marine-wet vertex (zero isolated inland saltwater pits).
// Passing `coarseOceanWet` ensures identical cross-cell ocean seeds for both global and local `columns`.
bool marineSubmergedConnected(const grid::DetailGrid& detail,
                              std::span<const int32_t> vertices,
                              std::span<const LandformColumn> columns,
                              std::span<const LandformLayers> relief,
                              double seaLevel,
                              std::span<const uint8_t> coarseOceanWet = {});

// Projects coastal relief on `owner` onto volumetric marine water equilibrium V_water(H) = V_alloc
// (derived from authoritative ocean.marineCellM3 when supplied, falling back to pre-correction wet
// volume when absent) while strictly conserving per-layer rock volume (sum A_v r_l(v) = targetNetBulkM3[l]),
// layer thickness positivity, and marine connectivity at fixed sea level H.
void projectCoastalVolumetricEquilibrium(const grid::DetailGrid& detail,
                                         int owner,
                                         double seaLevel,
                                         std::span<const LandformColumn> columns,
                                         std::span<LandformLayers> relief,
                                         const std::array<double, 4>& targetNetBulkM3 = {},
                                         std::span<const uint8_t> coarseOceanWet = {},
                                         double allocatedMarineM3 = -1.0);

} // namespace derivean::landform
