#pragma once
#include "globe/fn/DrawGlobe.hpp"
#include "planet/service/PlanetControl.hpp"

namespace derivean::application {
// Only the desktop thread owns the display cache. The engine can commit while this frame is drawn.
struct DesktopScene {
    PlanetControl planet;
    PlanetControl::Frame prepared;
    render::GlobeCache cache;
    std::optional<render::OpaqueSurface> surface;
};
} // namespace derivean::application
