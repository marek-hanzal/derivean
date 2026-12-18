#pragma once

#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"
#include "camera/schema/VectorOverlayMode.hpp"

namespace derivean::render::world {

// Controls whether buildPlanetSurfaceMap eagerly computes every diagnostic layer and vector overlay or only the
// currently viewed overlay during active Deep-Time stepping.
struct PlanetSurfaceMapBuildOptions {
    bool buildAllDiagnosticLayers = true;
    engine::camera::OrbitalDiagnosticOverlayMode activeOverlayMode =
        engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface;
    engine::camera::VectorOverlayMode activeVectorOverlayMode = engine::camera::VectorOverlayMode::None;

    bool operator==(const PlanetSurfaceMapBuildOptions&) const = default;
};

} // namespace derivean::render::world
