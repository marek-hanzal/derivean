#pragma once
#include <cstddef>

namespace derivean::simulation::initialMixing {
struct Offer {
    std::size_t point;
    double meanSquaredRadius;
    double kilograms;
};
} // namespace derivean::simulation::initialMixing
