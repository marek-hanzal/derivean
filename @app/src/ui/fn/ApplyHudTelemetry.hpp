#pragma once

#include "world/type/FrameDiagnosticReport.hpp"

#include <RmlUi/Core/ElementDocument.h>

namespace derivean::application::ui {

// Populates all global conservation, radiative, performance, and inspector DOM elements on the HUD document.
void applyTelemetryReportToDocument(
    Rml::ElementDocument& document,
    const engine::world::FrameDiagnosticReport& report
);

} // namespace derivean::application::ui
