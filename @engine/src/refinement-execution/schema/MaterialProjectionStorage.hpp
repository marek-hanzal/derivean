#pragma once
#include <cstdint>

namespace derivean::engine::refinement {
struct MaterialProjectionStorage {
    std::uint64_t scratchBytes = 0;
    std::uint64_t copiedFieldBytes = 0;
};
} // namespace derivean::engine::refinement
