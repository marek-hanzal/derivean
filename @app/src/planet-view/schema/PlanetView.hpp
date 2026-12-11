#pragma once
#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"

namespace derivean::application {

struct PlanetView {
    bool mapOpen;
    bool flat;
    engine::camera::OrbitalDiagnosticOverlayMode layer;
    bool voronoi;
    bool hudVisible;
};

} // namespace derivean::application
