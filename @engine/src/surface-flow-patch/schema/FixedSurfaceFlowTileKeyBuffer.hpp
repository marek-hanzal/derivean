#pragma once

#include "surface-flow-patch/schema/WorldSurfaceFlowTileKey.hpp"

#include <array>
#include <cstddef>
#include <span>

namespace derivean::engine::surfaceFlowPatch {

// Stack-allocated fixed buffer holding up to 9 sorted canonical domain or Moore neighborhood tile keys with zero heap
// allocations.
struct FixedSurfaceFlowTileKeyBuffer {
    static constexpr std::size_t maximumTileKeyCount = 9U;

    std::array<WorldSurfaceFlowTileKey, maximumTileKeyCount> keys{};
    std::size_t count = 0U;

    [[nodiscard]] std::span<const WorldSurfaceFlowTileKey> span() const noexcept {
        return std::span<const WorldSurfaceFlowTileKey>(keys.data(), count);
    }
};

} // namespace derivean::engine::surfaceFlowPatch
