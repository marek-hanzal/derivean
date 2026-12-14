#pragma once
#include <cstddef>

namespace derivean::simulation::thermodynamics::mixture {
struct Transition {
    std::size_t componentIndex;
    double enthalpyJoules;
    double cubicMetersPerJoule;
};
} // namespace derivean::simulation::thermodynamics::mixture
