#pragma once

#include <RmlUi/Core/ElementDocument.h>

namespace derivean::simulation::liveCoolingLid { struct LiveCoolingLidState; }

namespace derivean::application::ui {

void publishLiveCoolingLid(Rml::ElementDocument& document, const simulation::liveCoolingLid::LiveCoolingLidState& state);

} // namespace derivean::application::ui
