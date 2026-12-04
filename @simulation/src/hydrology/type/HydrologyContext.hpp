#pragma once

#include "grid/type/IcoGrid.hpp"
#include "hydrology/type/HydrologyState.hpp"
#include "isostasy/type/TopographyState.hpp"
#include "ocean/type/OceanState.hpp"
#include "tectonics/type/CrustState.hpp"

#include <span>

namespace derivean::hydrology {

struct HydrologyContext {
    const grid::IcoGrid& grid;
    tectonics::CrustState& crust;
    const isostasy::TopographyState& topography;
    ocean::OceanState& ocean;
    HydrologyState& hydrology;
    std::span<const float> temperature;
    std::span<const float> precipitation;
    double& boundWater;
    double& eroded;
    double& deposited;
    double waterInventory{};
    double riverWaterVolumeM3{};
    std::span<const float> iceThicknessM{};
};

} // namespace derivean::hydrology
