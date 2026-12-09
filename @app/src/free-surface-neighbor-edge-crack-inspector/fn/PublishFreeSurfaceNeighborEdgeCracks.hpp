#pragma once

#include "free-surface-neighbor-edge-crack/constant/FreeSurfaceNeighborEdgeCrackFixture.hpp"
#include "free-surface-neighbor-edge-crack/schema/FreeSurfaceNeighborEdgeCrack.hpp"

namespace Rml { class ElementDocument; }

namespace derivean::application::ui {

void publishFreeSurfaceNeighborEdgeCracks(Rml::ElementDocument& document,
    const std::array<std::optional<freeSurfaceNeighborEdgeCrack::FreeSurfaceNeighborEdgeCrack>,
        freeSurfaceNeighborEdgeCrack::preparedDepthFractions.size()>& trials, bool bridgeRuptured);

} // namespace derivean::application::ui
