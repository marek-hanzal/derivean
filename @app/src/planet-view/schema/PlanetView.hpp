#pragma once
#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"

namespace derivean::application {

struct PlanetView {
    bool mapOpen;
    bool flat;
    engine::camera::OrbitalDiagnosticOverlayMode layer;
    bool voronoi;
    bool vectors;
    bool edges;
    bool hudVisible;
};

} // namespace derivean::application
