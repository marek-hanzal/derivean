#pragma once

#include "render-graph/constant/RenderGraphConstants.hpp"

#include <algorithm>
#include <cstdint>

namespace derivean::render::renderGraph {

// Closed intra-frame pass interval [firstPassIndex, lastPassIndex] during which a transient resource holds live data.
struct TransientResourceLifetime {
    std::uint32_t firstPassIndex = invalidRenderGraphPassIndex;
    std::uint32_t lastPassIndex = invalidRenderGraphPassIndex;

    [[nodiscard]] constexpr bool isActive() const noexcept {
        return firstPassIndex != invalidRenderGraphPassIndex && lastPassIndex != invalidRenderGraphPassIndex &&
               firstPassIndex <= lastPassIndex;
    }

    [[nodiscard]] constexpr bool overlaps(const TransientResourceLifetime& other) const noexcept {
        return isActive() && other.isActive() && firstPassIndex <= other.lastPassIndex &&
               other.firstPassIndex <= lastPassIndex;
    }

    constexpr void expandToIncludePass(std::uint32_t passIndex) noexcept {
        if (passIndex == invalidRenderGraphPassIndex) {
            return;
        }
        if (!isActive()) {
            firstPassIndex = passIndex;
            lastPassIndex = passIndex;
            return;
        }
        firstPassIndex = std::min(firstPassIndex, passIndex);
        lastPassIndex = std::max(lastPassIndex, passIndex);
    }
};

} // namespace derivean::render::renderGraph
