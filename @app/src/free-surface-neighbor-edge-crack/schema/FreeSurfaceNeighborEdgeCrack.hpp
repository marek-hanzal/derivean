#pragma once

#include "crack-tip-bridge-transfer/schema/CrackTipBridgeTransfer.hpp"

namespace derivean::application::freeSurfaceNeighborEdgeCrack {

struct FreeSurfaceNeighborEdgeCrack {
    simulation::edgeCrackTension::RestrainedTensileEdgeCrackResponse before;
    simulation::crackTipBridgeTransfer::CrackTipBridgeTransfer transfer;
};

} // namespace derivean::application::freeSurfaceNeighborEdgeCrack
