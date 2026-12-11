#pragma once

#include "math/schema/Vector3Double.hpp"

#include <cstdint>

namespace derivean::simulation::tectonicPlates {

struct TectonicPlateCellState {
    // 0 indicates molten magma ocean (no coherent solid lithosphere); >= 1 identifies a solid tectonic plate.
    std::uint32_t plateIdentifier = 0U;
    double lithosphereStressPascals = 0.0;
    double lithosphereYieldStrengthPascals = 0.0;
    double lithosphereDamage = 0.0;
    math::Vector3Double plateVelocityMetersPerSecond{};
    double plateSpeedMetersPerSecond = 0.0;
};

} // namespace derivean::simulation::tectonicPlates
