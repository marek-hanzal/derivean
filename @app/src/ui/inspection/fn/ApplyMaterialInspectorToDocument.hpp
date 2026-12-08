#pragma once

#include "ui/fn/ApplyHudTelemetry.hpp"

namespace derivean::application::ui {

void applyMaterialInspectorToDocument(
    Rml::ElementDocument& document,
    const engine::world::FrameDiagnosticReport& report
);

} // namespace derivean::application::ui
