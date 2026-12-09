#pragma once

#include "shear-fracture/schema/ShearBandReading.hpp"
#include "shear-fracture/schema/ShearContactLoading.hpp"

namespace derivean::simulation::shearFracture {

struct ShearContactReading {
    ShearContactLoading loading{};
    std::array<ShearBandReading, 2> bands{};
    double deeperStressChangeAtShallowFracturePascals = 0.0;

    bool operator==(const ShearContactReading&) const = default;
};

} // namespace derivean::simulation::shearFracture
