#pragma once

#include "ui/schema/HudClockTelemetry.hpp"

#include <RmlUi/Core/ElementDocument.h>

namespace derivean::application::ui {

void applyClockTelemetryToDocument(Rml::ElementDocument& document, const HudClockTelemetry& telemetry);

} // namespace derivean::application::ui
