#pragma once

#include "thermal-globe/schema/GlobeCellVisualRecord.hpp"
#include "thermal-globe/schema/GlobeEdgeOverlayRecord.hpp"

#include <span>

namespace derivean::render::world {

// Non-owning upload view selecting either background-packed visual records or on-demand scratch buffers.
struct GlobeVisualUploadView {
    std::span<const GlobeCellVisualRecord> cellVisuals;
    std::span<const GlobeEdgeOverlayRecord> edgeOverlays;
};

} // namespace derivean::render::world
