#pragma once

#include "planet-cell-mcp/constant/PlanetCellMcpLimits.hpp"
#include "planet-cell-mcp/schema/PlanetCellQueryField.hpp"
#include "planet-cell-mcp/schema/PlanetCellQueryOrder.hpp"

#include <cstddef>
#include <optional>

namespace derivean::application {

struct PlanetCellQueryRequest {
    PlanetCellQueryField field = PlanetCellQueryField::AreaSquareMeters;
    PlanetCellQueryOrder order = PlanetCellQueryOrder::Descending;
    std::size_t limit = defaultPlanetCellQueryLimit;
    std::optional<double> minimumValue{};
    std::optional<double> maximumValue{};
};

} // namespace derivean::application
