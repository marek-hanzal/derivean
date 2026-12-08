#pragma once

#include "planet/type/ElevationHistogram.hpp"

#include <RmlUi/Core/ElementDocument.h>

namespace derivean::application::ui {

void applyElevationHistogramToDocument(
    Rml::ElementDocument& document,
    const simulation::planet::ElevationHistogram& histogram
);

} // namespace derivean::application::ui
