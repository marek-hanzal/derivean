#pragma once

#include <array>

namespace derivean::simulation::postImpact {

struct PostImpactMeltPressureLayer {
    double shallowDepthMeters;
    double deepDepthMeters;
    double crossSectionSquareMeters;
    std::array<double, 2> overburdenPressuresPascals;
    double firstMinusSecondPascals;
};

} // namespace derivean::simulation::postImpact
