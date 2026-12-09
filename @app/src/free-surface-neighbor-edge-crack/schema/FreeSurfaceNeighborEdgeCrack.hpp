#pragma once

#include "edge-crack-tension/schema/TensileEdgeCrackResponse.hpp"

namespace derivean::application::freeSurfaceNeighborEdgeCrack {

struct FreeSurfaceNeighborEdgeCrack {
    simulation::edgeCrackTension::TensileEdgeCrackResponse before;
    simulation::edgeCrackTension::TensileEdgeCrackResponse after;
};

} // namespace derivean::application::freeSurfaceNeighborEdgeCrack
