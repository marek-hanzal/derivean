#pragma once

#include <cstdint>
#include <string_view>
#include <vector>

namespace derivean::render::renderGraph {

// One ordered render or compute pass node declaring the logical transient resources it reads and writes.
struct RenderGraphPassNode {
    std::uint32_t passIndex = 0U;
    std::string_view passName{};
    std::vector<std::uint32_t> readTextureIdentifiers{};
    std::vector<std::uint32_t> writeTextureIdentifiers{};
    std::vector<std::uint32_t> readBufferIdentifiers{};
    std::vector<std::uint32_t> writeBufferIdentifiers{};
};

} // namespace derivean::render::renderGraph
