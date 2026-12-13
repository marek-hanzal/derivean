#pragma once

#include "world-lava/schema/LavaLobe.hpp"

#include <cstdint>
#include <vector>

namespace derivean::world {

struct LavaRelief {
    std::vector<LavaLobe> lobes{};
    std::vector<std::uint32_t> offsets{};
    std::vector<std::uint32_t> indices{};
    std::vector<double> maximumThicknessMeters{};
};

} // namespace derivean::world
