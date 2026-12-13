#pragma once
#include "silicate-motion/schema/Transport.hpp"
#include "world-material/schema/MaterialInventory.hpp"

namespace derivean::simulation::motion {
bool applyTransport(Transport& transport, world::MaterialInventory& inventory, double& mechanicalChange);
}
