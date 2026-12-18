#pragma once

#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"
#include "camera/schema/VectorOverlayMode.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "thermal-globe/schema/GlobeCellVisualRecord.hpp"
#include "thermal-globe/schema/GlobeEdgeOverlayRecord.hpp"

#include <vector>

namespace derivean::render::world {

void packGlobeVisualRecords(const PlanetSurfaceMap& surfaceMap,
                            engine::camera::OrbitalDiagnosticOverlayMode overlayMode,
                            engine::camera::VectorOverlayMode vectorOverlayMode, bool showEdgeOverlay,
                            std::vector<GlobeCellVisualRecord>& cellVisualsOut,
                            std::vector<GlobeEdgeOverlayRecord>& edgeOverlaysOut);

} // namespace derivean::render::world
