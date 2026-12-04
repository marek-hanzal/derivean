#pragma once

#include "geometry/type/Vec3.hpp"
#include "geomorphology/fn/Landform.hpp"
#include "geomorphology/fn/LandformFlow.hpp"
#include "tectonics/type/SurfaceExchange.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "petrology/constant/Crust.hpp"

#include <array>
#include <cstdint>
#include <limits>
#include <span>
#include <vector>

namespace derivean::grid {
struct DetailGrid;
struct TriangleSample;
} // namespace derivean::grid

namespace derivean::geomorphology::detail {

inline constexpr std::array<double, 4> BulkScale{
    1.0, 1.0,
    petrology::FelsicDensity / petrology::SedimentDensity,
    petrology::BasaltDensity / petrology::SedimentDensity,
};
// Float storage guard matching LayerSampleGuard in ChannelCapacity.cpp so
// summing four rounded float layers stays strictly within grid.layerGuard * margin.
inline constexpr double LayerFloatGuard = 1.0 - 8.0 * std::numeric_limits<float>::epsilon();

struct RegionalColumn {
    LandformLayers base{};
    double head{ocean::DryWaterLevel};
    double runoff{};
    float solid{};
    bool stable{};
};

struct LandformWorkspace {
    std::vector<RegionalColumn> regional;
    std::vector<geometry::Vec3> departure;
    std::vector<int32_t> sourceHint;
    std::vector<uint8_t> trace;
    std::vector<uint8_t> affected;
    std::vector<int32_t> affectedOwners;
    std::vector<LandformColumn> columns;
    std::vector<uint8_t> dirtyOwner;
};

LandformWorkspace& landformWorkspace();
void buildRegionalColumns(const planet::Planet& planet, const grid::DetailGrid& detail,
                          bool routing, core::Workers* workers, std::vector<RegionalColumn>& columns);
LandformColumn readColumn(const planet::Planet& planet, const grid::DetailGrid& detail,
                          std::span<const RegionalColumn> regional, int vertex, const grid::TriangleSample& anchor);
void limitVertexRelief(const grid::DetailGrid& grid, const LandformColumn& column, std::array<double, 4>& h);
std::span<const int32_t> ownedVertices(const grid::DetailGrid& detail, int owner);

void placeRegionalExchange(const grid::DetailGrid& detail,
                           std::span<const LandformColumn> columns,
                           std::span<const LandformFlow> flow, const tectonics::SurfaceExchange& exchange,
                           Landform& output, int owner);
void reconcileLandform(planet::Planet& planet, core::Workers* workers);

} // namespace derivean::geomorphology::detail
