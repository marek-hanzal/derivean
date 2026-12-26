#pragma once

#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"
#include "camera/schema/VectorOverlayMode.hpp"
#include "thermal-globe/schema/GlobeCellVisualRecord.hpp"
#include "thermal-globe/schema/GlobeEdgeOverlayRecord.hpp"

#include <vector>

namespace derivean::render::world {

// Background-packed GPU storage buffer payloads prepared alongside a PlanetSurfaceMap so the UI
// thread performs only a direct transfer-buffer copy on map arrival.
struct PrePackedGlobeVisuals {
    engine::camera::OrbitalDiagnosticOverlayMode overlayMode =
        engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface;
    engine::camera::VectorOverlayMode vectorOverlayMode = engine::camera::VectorOverlayMode::None;
    bool showEdgeOverlay = false;
    std::vector<GlobeCellVisualRecord> cellVisuals;
    std::vector<GlobeEdgeOverlayRecord> edgeOverlays;
};

} // namespace derivean::render::world
