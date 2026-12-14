#pragma once
#include <cstdint>

namespace derivean::simulation::hydrostatic {
struct ComponentFraction {
    std::uint32_t component;
    double massFraction;
};
} // namespace derivean::simulation::hydrostatic
