#pragma once

#include "granular-pile/schema/GranularPileState.hpp"

namespace Rml {
class ElementDocument;
}

namespace derivean::application::ui {

[[nodiscard]] bool publishGranularPileReadings(Rml::ElementDocument& document,
    simulation::granularPile::GranularPileState current, simulation::granularPile::GranularPileState initial);

} // namespace derivean::application::ui
