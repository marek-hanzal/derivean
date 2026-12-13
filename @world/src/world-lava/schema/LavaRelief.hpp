#pragma once

#include "world-lava/schema/LavaBand.hpp"
#include "world-lava/schema/LavaLobe.hpp"
#include "world-lava/schema/LavaStencil.hpp"

#include <cstdint>
#include <vector>

namespace derivean::world {

struct LavaRelief {
    std::vector<LavaLobe> lobes{};
    std::vector<std::uint32_t> offsets{};
    std::vector<std::uint32_t> indices{};
    std::vector<double> maximumThicknessMeters{};
    std::vector<std::size_t> stencilOffsets{};
    std::vector<LavaStencil> stencils{};
    std::vector<LavaBand> bands{};
};

} // namespace derivean::world
