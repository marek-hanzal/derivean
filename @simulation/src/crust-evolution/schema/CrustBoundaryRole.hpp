#pragma once

#include <cstdint>

namespace derivean::simulation::crustEvolution {

// Physical tectonic boundary regime combining rigid-plate kinematics with crustal composition and buoyancy.
enum class CrustBoundaryRole : std::uint8_t {
    Interior = 0U,
    DivergentRidge = 1U,
    ContinentalRift = 2U,
    OceanicSubduction = 3U,
    ContinentalCollision = 4U,
    TransformFault = 5U,
    StationarySuture = 6U,
};

} // namespace derivean::simulation::crustEvolution
