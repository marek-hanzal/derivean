#pragma once

#include "grid/type/IcoGrid.hpp"
#include "hydrology/type/HydrologyState.hpp"
#include "isostasy/type/TopographyState.hpp"
#include "landform/type/Landform.hpp"
#include "ocean/type/OceanState.hpp"
#include "rheology/type/LidState.hpp"
#include "tectonics/type/CrustState.hpp"

#include <memory>
#include <span>

namespace derivean::channels {

struct RiverWater;

struct ChannelEvolutionContext {
    const grid::IcoGrid& grid;
    const tectonics::CrustState& crust;
    const rheology::LidState& lid;
    const isostasy::TopographyState& topography;
    const ocean::OceanState& ocean;
    const hydrology::HydrologyState& hydrology;
};

struct ChannelFlowContext {
    const grid::IcoGrid& grid;
    const isostasy::TopographyState& topography;
    const landform::Landform* landform{};
};

struct RiverWaterContext {
    const grid::IcoGrid& grid;
    const tectonics::CrustState& crust;
    const isostasy::TopographyState& topography;
    ocean::OceanState& ocean;
    hydrology::HydrologyState& hydrology;
    std::span<const float> temperature;
    std::span<const float> precipitation;
    const landform::Landform* landform{};
    std::shared_ptr<const RiverWater>& riverWater;
    double waterInventory{};
};

struct RiverSampleContext {
    const grid::IcoGrid& grid;
    const landform::Landform* landform{};
    const RiverWater* riverWater{};
};

} // namespace derivean::channels
