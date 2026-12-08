#pragma once

#include "granular-slope/schema/GranularSlopeReadings.hpp"
#include "granular-slope/schema/GranularSlopeState.hpp"

namespace Rml {
class ElementDocument;
}

namespace derivean::application::ui {

bool publishGranularSlopeReadings(Rml::ElementDocument& document,
    const simulation::granularSlope::GranularSlopeReadings& current,
    const simulation::granularSlope::GranularSlopeReadings& initial,
    const simulation::granularSlope::GranularSlopeState& state, double leftToRightMassKilograms);

} // namespace derivean::application::ui
