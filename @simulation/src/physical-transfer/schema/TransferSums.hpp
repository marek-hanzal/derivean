#pragma once
#include "matter/schema/CompensatedSum.hpp"
#include <cstdint>
#include <map>

namespace derivean::simulation::transfer::detail {
// Keep the separate kinetic term until the new velocity is known, including for large common velocities.
struct TransferSums {
    std::map<std::uint32_t, world::CompensatedSum> components;
    world::CompensatedSum internalEnergy;
    world::CompensatedSum kineticEnergy;
    world::CompensatedSum momentumX;
    world::CompensatedSum momentumY;
    world::CompensatedSum momentumZ;
};
} // namespace derivean::simulation::transfer::detail
