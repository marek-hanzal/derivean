#pragma once

#include "grid/type/DetailGrid.hpp"
#include "grid/type/IcoGrid.hpp"
#include "hydrology/type/HydrologyState.hpp"
#include "isostasy/type/TopographyState.hpp"
#include "landform/type/Landform.hpp"
#include "ocean/type/OceanState.hpp"
#include "rheology/type/LidState.hpp"
#include "tectonics/type/CrustState.hpp"

#include <memory>
#include <span>

namespace derivean::geomorphology {

struct AdvanceLandformContext {
    std::shared_ptr<const grid::IcoGrid> grid;
    const tectonics::CrustState& crust;
    const rheology::LidState& lid;
    const isostasy::TopographyState& topography;
    const ocean::OceanState& ocean;
    hydrology::HydrologyState& hydrology;
    std::span<const float> temperature;
    std::span<const float> precipitation;
    double time{};
    std::shared_ptr<const landform::Landform>& landform;
    std::shared_ptr<const grid::DetailGrid> catchmentDetail{};
};

struct HypsometryInput {
    const grid::IcoGrid* grid{};
    const tectonics::CrustState& crust;
    const rheology::LidState& lid;
    const isostasy::TopographyState& topography;
    const ocean::OceanState& ocean;
    double lithosphereM{};
    std::span<const double> freshwaterLevel{};
};

} // namespace derivean::geomorphology
