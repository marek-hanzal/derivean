#pragma once
#include "forsterite/schema/Isobar.hpp"
#include <array>
#include <cstddef>

namespace derivean::simulation::forsterite {
// The same heat capacity makes all pairwise Gibbs differences affine in temperature.
struct SolidEnvelope {
    std::array<Isobar, 5> branches{};
    std::array<double, 5> startsKelvin{};
    std::size_t count = 0;
};
} // namespace derivean::simulation::forsterite
