#pragma once

#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"
#include "planet-cell-mcp/schema/PlanetCellQueryField.hpp"

#include <optional>
#include <string_view>

namespace derivean::application {

struct PlanetCellQueryFieldDescriptor {
    PlanetCellQueryField field;
    std::string_view name;
    std::string_view unit;
    std::optional<engine::camera::OrbitalDiagnosticOverlayMode> depthLayer{};
};

} // namespace derivean::application
