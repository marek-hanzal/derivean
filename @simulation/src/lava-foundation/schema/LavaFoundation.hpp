#pragma once

#include "silicate-strength/schema/SilicateStrength.hpp"
#include "world-lava/schema/LavaDeposit.hpp"

#include <span>

namespace derivean::simulation::planet {

struct LavaFoundation {
    std::span<const world::LavaDeposit> deposits{};
    double densityKilogramsPerCubicMeter{};
    // Only private advection can change channel stocks after the banks move.
    std::span<world::LavaDeposit> moving{};
    std::span<const SilicateStrength> strength{};
    double gravityMetersPerSecondSquared{};
};

} // namespace derivean::simulation::planet
