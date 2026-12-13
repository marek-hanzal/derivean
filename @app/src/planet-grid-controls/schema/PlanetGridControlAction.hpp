#pragma once

#include <optional>

namespace derivean::application::ui {

struct PlanetGridControlAction {
    enum class Depth { Outward, Inward, OuterBoundary, InnerBoundary, Top, Surface, Center };
    std::optional<Depth> depth;
    bool toggleGrid = false;
};

} // namespace derivean::application::ui
