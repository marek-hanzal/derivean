#pragma once

#include "math/schema/Vector3Double.hpp"

#include <cstdint>

namespace derivean::simulation::tectonicPlates {

struct TectonicPlateRecord {
    std::uint32_t plateIdentifier = 0U;
    std::uint32_t cellCount = 0U;
    double areaSquareMeters = 0.0;
    double areaFraction = 0.0;
    math::Vector3Double centroidDirection{};
    math::Vector3Double eulerPoleAngularVelocityRadiansPerSecond{};
    double rootMeanSquareSpeedMetersPerSecond = 0.0;
    double maximumSpeedMetersPerSecond = 0.0;
};

} // namespace derivean::simulation::tectonicPlates
