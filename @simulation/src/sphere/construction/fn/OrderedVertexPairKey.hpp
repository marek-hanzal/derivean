#pragma once

#include <algorithm>
#include <cstdint>

namespace derivean::simulation::sphere {

inline std::uint64_t makeOrderedVertexPairKey(std::uint32_t firstVertex, std::uint32_t secondVertex) noexcept {
    const std::uint32_t lowVertex = std::min(firstVertex, secondVertex);
    const std::uint32_t highVertex = std::max(firstVertex, secondVertex);
    return (static_cast<std::uint64_t>(lowVertex) << 32U) | static_cast<std::uint64_t>(highVertex);
}

} // namespace derivean::simulation::sphere
