#pragma once

#include "planet-surface-clock/schema/SurfaceCoolingReadings.hpp"

namespace Rml { class ElementDocument; }

namespace derivean::application::ui {

void publishSurfaceStrip(Rml::ElementDocument& document, const SurfaceCoolingReadings& readings);

} // namespace derivean::application::ui
