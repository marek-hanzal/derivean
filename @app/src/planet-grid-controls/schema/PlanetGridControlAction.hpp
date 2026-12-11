#pragma once

#include <cstdint>
#include <optional>

namespace derivean::application::ui {

struct PlanetGridControlAction {
    std::optional<std::uint32_t> targetSubdivisionLevel;
    bool toggleVoronoiGrid = false;
};

} // namespace derivean::application::ui
