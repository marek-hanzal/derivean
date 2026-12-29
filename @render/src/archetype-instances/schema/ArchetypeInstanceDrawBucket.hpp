#pragma once

#include <cstdint>

namespace derivean::render::archetypeInstances {

// Contiguous per-category GPU instance slice in the frame staging buffer:
//   [firstInstance, firstInstance + cameraInstanceCount) = frustum-visible camera instances
//   [firstInstance, firstInstance + cameraInstanceCount + shadowOnlyInstanceCount) = all shadow-casting instances
// enabling 1 hardware instanced draw call per category across every active near-field tile.
struct ArchetypeInstanceDrawBucket {
    std::uint32_t firstInstance = 0U;
    std::uint32_t cameraInstanceCount = 0U;
    std::uint32_t shadowOnlyInstanceCount = 0U;
    std::uint16_t categoryCode = 0U;

    [[nodiscard]] constexpr std::uint32_t totalShadowInstanceCount() const noexcept {
        return cameraInstanceCount + shadowOnlyInstanceCount;
    }
};

} // namespace derivean::render::archetypeInstances
