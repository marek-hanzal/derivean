#pragma once

#include "droplet-settling/schema/LiquidSettlingProperties.hpp"

#include <cstddef>

namespace derivean::simulation::radialSegregation {

struct RadialSegregationConfiguration {
    double radiusMeters;
    double dispersedVolumeFraction;
    std::size_t shellCount;
    dropletSettling::LiquidSettlingProperties material;
};

} // namespace derivean::simulation::radialSegregation
