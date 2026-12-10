#pragma once

#include "planet-cell-mcp/schema/PlanetCellQueryField.hpp"

#include <string_view>

namespace derivean::application {

struct PlanetCellQueryFieldDescriptor {
    PlanetCellQueryField field;
    std::string_view name;
    std::string_view unit;
};

} // namespace derivean::application
