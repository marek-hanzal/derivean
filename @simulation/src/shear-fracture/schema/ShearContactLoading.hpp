#pragma once

#include <array>

namespace derivean::simulation::shearFracture {

struct ShearContactLoading {
    double sharedSolidDepthMeters = 0.0;
    double imposedOffsetMeters = 0.0;
    double directionFromSharedBank = 1.0;
    std::array<double, 2> frictionLimitsPascals{};
    double strikeLengthMeters = 0.0;

    bool operator==(const ShearContactLoading&) const = default;
};

} // namespace derivean::simulation::shearFracture
