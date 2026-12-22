#pragma once

#include <cstdint>

namespace derivean::simulation::columnFlexure {

struct TrenchStencilCell {
    std::uint32_t cellIndex = 0U;
    double seawardDistanceMeters = 0.0;
    double geodesicDistanceSquaredMeters = 0.0;
    double cellAreaSquareMeters = 0.0;
    double oceanicGate = 1.0;
};

} // namespace derivean::simulation::columnFlexure
