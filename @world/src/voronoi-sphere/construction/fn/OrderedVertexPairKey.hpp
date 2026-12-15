#pragma once

#include <algorithm>
#include <cstdint>

namespace derivean::world::voronoiSphere {

[[nodiscard]] inline std::uint64_t makeOrderedVertexPairKey(std::uint32_t firstVertex,
                                                            std::uint32_t secondVertex) noexcept {
    const std::uint64_t minimumVertex = std::min(firstVertex, secondVertex);
    const std::uint64_t maximumVertex = std::max(firstVertex, secondVertex);
    return (minimumVertex << 32U) | maximumVertex;
}

} // namespace derivean::world::voronoiSphere
