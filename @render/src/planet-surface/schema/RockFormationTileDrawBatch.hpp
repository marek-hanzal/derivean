#pragma once

#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::render::world {

// Per-tile indexed draw slice inside RockFormationRenderer's packed GPU vertex storage and uint16 or uint32 index
// buffers.
struct RockFormationTileDrawBatch {
    glm::vec4 geologicalStructure{};
    std::uint32_t baseVertexOffset = 0U;
    std::uint32_t firstIndex = 0U;
    std::uint32_t indexCount = 0U;
};

} // namespace derivean::render::world
