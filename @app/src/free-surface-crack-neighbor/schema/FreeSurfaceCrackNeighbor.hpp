#pragma once

#include "crack-neighbor-opening/schema/CrackNeighborOpening.hpp"
#include "crack-neighbor-opening/schema/PrestressedCrackNeighborOpening.hpp"

#include <optional>

namespace derivean::application::freeSurfaceCrackNeighbor {

struct FreeSurfaceCrackNeighbor {
    std::optional<simulation::crackNeighborOpening::CrackNeighborOpening> control;
    std::optional<simulation::crackNeighborOpening::PrestressedCrackNeighborOpening> prestressed;
};

} // namespace derivean::application::freeSurfaceCrackNeighbor
