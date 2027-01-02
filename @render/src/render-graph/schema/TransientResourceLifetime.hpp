#pragma once

#include "render-graph/constant/RenderGraphConstants.hpp"

#include <algorithm>
#include <cstdint>

namespace derivean::render::renderGraph {

// Closed intra-frame pass interval [firstPassIndex, lastPassIndex] and compiled execution-wave interval
// [firstWaveIndex, lastWaveIndex] during which a transient resource holds live data.
struct TransientResourceLifetime {
    std::uint32_t firstPassIndex = invalidRenderGraphPassIndex;
    std::uint32_t lastPassIndex = invalidRenderGraphPassIndex;
    std::uint32_t firstWaveIndex = invalidRenderGraphPassIndex;
    std::uint32_t lastWaveIndex = invalidRenderGraphPassIndex;

    [[nodiscard]] constexpr bool isActive() const noexcept {
        return firstPassIndex != invalidRenderGraphPassIndex && lastPassIndex != invalidRenderGraphPassIndex &&
               firstPassIndex <= lastPassIndex;
    }

    [[nodiscard]] constexpr bool isWaveActive() const noexcept {
        return firstWaveIndex != invalidRenderGraphPassIndex && lastWaveIndex != invalidRenderGraphPassIndex &&
               firstWaveIndex <= lastWaveIndex;
    }

    [[nodiscard]] constexpr bool overlaps(const TransientResourceLifetime& other) const noexcept {
        return isActive() && other.isActive() && firstPassIndex <= other.lastPassIndex &&
               other.firstPassIndex <= lastPassIndex;
    }

    [[nodiscard]] constexpr bool overlapsWave(const TransientResourceLifetime& other) const noexcept {
        if (isWaveActive() && other.isWaveActive()) {
            return firstWaveIndex <= other.lastWaveIndex && other.firstWaveIndex <= lastWaveIndex;
        }
        return overlaps(other);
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

    constexpr void expandToIncludeWave(std::uint32_t waveIndex) noexcept {
        if (waveIndex == invalidRenderGraphPassIndex) {
            return;
        }
        if (!isWaveActive()) {
            firstWaveIndex = waveIndex;
            lastWaveIndex = waveIndex;
            return;
        }
        firstWaveIndex = std::min(firstWaveIndex, waveIndex);
        lastWaveIndex = std::max(lastWaveIndex, waveIndex);
    }
};

} // namespace derivean::render::renderGraph
