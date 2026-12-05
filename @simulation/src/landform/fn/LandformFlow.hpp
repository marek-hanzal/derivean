#pragma once

#include "landform/type/Landform.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "petrology/constant/Crust.hpp"

#include <array>
#include <cstdint>
#include <limits>
#include <span>
#include <vector>

namespace derivean::core { class Workers; }
namespace derivean::grid {
struct DetailGrid;
struct TriangleSample;
} // namespace derivean::grid

namespace derivean::landform {

inline constexpr std::array<double, 4> BulkScale{
    1.0, 1.0,
    petrology::FelsicDensity / petrology::SedimentDensity,
    petrology::BasaltDensity / petrology::SedimentDensity,
};
// Float storage guard matching LayerSampleGuard in ChannelCapacity.cpp so
// summing four rounded float layers stays strictly within grid.layerGuard * margin.
inline constexpr double LayerFloatGuard = 1.0 - 8.0 * std::numeric_limits<float>::epsilon();

struct LandformColumn {
    LandformLayers base{};
    float ground{};
    float runoff{};
    float head{};
    float dryOrWetMargin{}; // Positive in air and negative beneath a verified standing head.
    bool stableBasin{};
    bool coastalMarine{}; // Solid coastal vertex eligible for volumetric V_water(H) coastline refinement.
    bool submerged{};
    bool solid{};
    bool oceanConnected{true}; // Unified marine-wetness gate matching TerrainColumn::oceanConnected.
    double allocatedMarineM3{-1.0}; // Authoritative owner ocean.marineCellM3 (< 0 when absent -> fallback).
};

struct RegionalColumn {
    LandformLayers base{};
    double head{ocean::DryWaterLevel};
    double runoff{};
    float solid{};
    bool stable{};
    bool deepOceanOwner{}; // true when owner and its 2-ring are uniformly open ocean below seaLevel - 1 m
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

struct LandformWorkspace {
    std::vector<RegionalColumn> regional;
    std::vector<geometry::Vec3> departure;
    std::vector<int32_t> sourceHint;
    std::vector<uint8_t> trace;
    std::vector<uint8_t> affected;
    std::vector<uint8_t> pureOceanSkipped;
    std::vector<int32_t> affectedOwners;
    std::vector<LandformColumn> columns;
    std::vector<uint8_t> dirtyOwner;
};

LandformWorkspace& landformWorkspace();
std::span<const int32_t> ownedVertices(const grid::DetailGrid& detail, int owner);
void buildRegionalColumns(const LandformColumnContext& ctx, const grid::DetailGrid& detail,
                          bool routing, core::Workers* workers, std::vector<RegionalColumn>& columns);
LandformColumn readColumn(const LandformColumnContext& ctx, const grid::DetailGrid& detail,
                          std::span<const RegionalColumn> regional, int vertex, const grid::TriangleSample& anchor);
void limitVertexRelief(const grid::DetailGrid& grid, const LandformColumn& column, std::array<double, 4>& h);

std::vector<LandformFlow> routeLandformRunoff(const grid::DetailGrid& grid,
                                              std::span<const LandformColumn> column,
                                              std::span<const LandformLayers> advected,
                                              core::Workers* workers,
                                              LandformDrainage* drainageOut = nullptr);

std::vector<LandformColumn> readRiverTerrain(const LandformColumnContext& ctx, core::Workers* workers);

LandformDrainage routeLandformChannels(const grid::DetailGrid& grid, std::span<const LandformColumn> column,
                                       std::span<const LandformLayers> relief, core::Workers* workers);

} // namespace derivean::landform
