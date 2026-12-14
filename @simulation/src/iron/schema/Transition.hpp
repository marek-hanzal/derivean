#pragma once
#include "iron/schema/Branch.hpp"

namespace derivean::simulation::iron {
struct Transition {
    const Branch& lower;
    const Branch& upper;
    double minimumKelvin;
    double maximumKelvin;
};
} // namespace derivean::simulation::iron
