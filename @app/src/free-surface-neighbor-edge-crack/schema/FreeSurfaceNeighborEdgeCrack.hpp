#pragma once

#include "edge-crack-tension/schema/RestrainedTensileEdgeCrackResponse.hpp"

namespace derivean::application::freeSurfaceNeighborEdgeCrack {

struct FreeSurfaceNeighborEdgeCrack {
    simulation::edgeCrackTension::RestrainedTensileEdgeCrackResponse before;
    simulation::edgeCrackTension::RestrainedTensileEdgeCrackResponse after;
};

} // namespace derivean::application::freeSurfaceNeighborEdgeCrack
