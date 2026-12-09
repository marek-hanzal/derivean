#pragma once

#include "free-surface-crack-neighbor/schema/FreeSurfaceCrackNeighbor.hpp"

namespace Rml { class ElementDocument; }

namespace derivean::application::ui {

void publishFreeSurfaceCrackNeighbor(Rml::ElementDocument& document,
    const freeSurfaceCrackNeighbor::FreeSurfaceCrackNeighbor& reading, bool bridgeRuptured);

} // namespace derivean::application::ui
