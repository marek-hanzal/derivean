#pragma once
#include "silicate-motion/fn/ReferenceProfile.hpp"
#include "silicate-motion/schema/Transport.hpp"

namespace derivean::simulation::motion {
bool gather(Transport& transport, world::MaterialInventory& inventory, const magma::MagmaOcean& ocean,
            std::span<const ReferenceLayer> profile, double seconds);
} // namespace derivean::simulation::motion
