#pragma once

#include "crack-neighbor-opening/schema/CrackNeighborOpening.hpp"

#include <optional>

namespace Rml { class ElementDocument; }

namespace derivean::application::ui {

void publishFreeSurfaceCrackNeighbor(Rml::ElementDocument& document,
    const std::optional<simulation::crackNeighborOpening::CrackNeighborOpening>& reading, bool bridgeRuptured);

} // namespace derivean::application::ui
