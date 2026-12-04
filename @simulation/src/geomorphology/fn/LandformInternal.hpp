#pragma once

#include "geomorphology/fn/Landform.hpp"
#include "landform/fn/LandformFlow.hpp"
#include "tectonics/type/SurfaceExchange.hpp"

#include <span>

namespace derivean::grid { struct DetailGrid; }

namespace derivean::geomorphology::detail {

void placeRegionalExchange(const grid::DetailGrid& detail,
                           std::span<const landform::LandformColumn> columns,
                           std::span<const landform::LandformFlow> flow,
                           const tectonics::SurfaceExchange& exchange,
                           landform::Landform& output, int owner);
void reconcileLandform(AdvanceLandformContext& ctx, core::Workers* workers);

} // namespace derivean::geomorphology::detail
