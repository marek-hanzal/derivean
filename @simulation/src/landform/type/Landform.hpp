#pragma once

#include "geometry/type/Vec3.hpp"
#include "grid/type/IcoGrid.hpp"
#include "hydrology/type/HydrologyState.hpp"
#include "isostasy/type/TopographyState.hpp"
#include "ocean/type/OceanState.hpp"
#include "tectonics/type/CrustState.hpp"

#include <array>
#include <cstdint>
#include <memory>
#include <span>
#include <vector>

namespace derivean::grid { struct DetailGrid; }
namespace derivean::channels { struct Channels; }

namespace derivean::landform {

// Geometric metres of felsic rock, basalt, felsic cover and basaltic cover.
// Negative values denote material removed relative to the regional column.
using LandformLayers = std::array<float, 4>;

struct LandformSample {
    LandformLayers layers{};
    geometry::Vec3 gradient;
};

struct Landform {
    std::shared_ptr<const grid::DetailGrid> grid;
    std::shared_ptr<const channels::Channels> channels;
    std::vector<LandformLayers> relief;
    std::vector<uint8_t> active;
    double years{};
};

struct LandformColumnContext {
    const grid::IcoGrid& grid;
    const tectonics::CrustState& crust;
    const isostasy::TopographyState& topography;
    const ocean::OceanState& ocean;
    const hydrology::HydrologyState& hydrology;
    std::span<const float> temperature;
    std::span<const float> precipitation;
    const Landform* landform{};
};

} // namespace derivean::landform
