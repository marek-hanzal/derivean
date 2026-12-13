#pragma once

#include <cstdint>

namespace derivean::simulation::planet {

struct FaceNormalStencil {
    std::uint32_t center{};
    std::uint32_t first{};
    std::uint32_t second{};
    double firstWeight{};
    double secondWeight{};
};

} // namespace derivean::simulation::planet
