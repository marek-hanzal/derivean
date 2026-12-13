#pragma once

#include "world-lava/constant/LavaMesh.hpp"

#include <array>
#include <cstdint>

namespace derivean::world {

struct LavaBand {
    double outerSquared{};
    double innerSquared{};
    std::array<double, lavaSectors> coefficients{};
    std::array<std::uint8_t, lavaSectors> indices{};
    std::size_t count{};
};

} // namespace derivean::world
