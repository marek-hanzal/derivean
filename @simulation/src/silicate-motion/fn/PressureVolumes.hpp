#pragma once
#include "magma/schema/MagmaOcean.hpp"
#include "world-material/schema/MaterialInventory.hpp"

namespace derivean::simulation::motion {
bool pressureVolumes(world::MaterialInventory& inventory, const magma::MagmaOcean& ocean);
} // namespace derivean::simulation::motion
