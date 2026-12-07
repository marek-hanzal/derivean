#pragma once

#include "world/type/FrameDiagnosticReport.hpp"

#include <RmlUi/Core/ElementDocument.h>

namespace derivean::application::ui {

void applyOrbitalControlsOverlayAndHistogramToDocument(
    Rml::ElementDocument& document,
    const engine::world::FrameDiagnosticReport& report
);

} // namespace derivean::application::ui
