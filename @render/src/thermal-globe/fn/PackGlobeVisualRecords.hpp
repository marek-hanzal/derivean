#pragma once

#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "thermal-globe/schema/GlobeCellVisualRecord.hpp"
#include "thermal-globe/schema/GlobeEdgeOverlayRecord.hpp"

#include <vector>

namespace derivean::render::world {

void packGlobeCellVisualRecords(const PlanetSurfaceMap& regionalMap,
                                engine::camera::OrbitalDiagnosticOverlayMode mapMode, bool showVectorOverlay,
                                std::vector<GlobeCellVisualRecord>& recordsOut);

void packGlobeEdgeOverlayRecords(const PlanetSurfaceMap& regionalMap, std::vector<GlobeEdgeOverlayRecord>& recordsOut);

} // namespace derivean::render::world
