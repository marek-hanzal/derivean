#pragma once

#include <cstdint>
#include <optional>

namespace derivean::application::ui {

struct PlanetGridControlAction {
    enum class Depth { Outward, Inward, OuterBoundary, InnerBoundary, Top, Surface, Center };
    std::optional<Depth> depth;
    std::optional<std::uint32_t> targetPanelWidth;
    bool toggleGrid = false;
};

} // namespace derivean::application::ui
