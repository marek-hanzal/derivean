#pragma once
#include <cstdint>
#include <vector>

namespace derivean::engine::terrainDetail {
struct CoveragePlan {
    std::vector<std::uint32_t> rebuild;
    std::vector<bool> retain;
};
} // namespace derivean::engine::terrainDetail
