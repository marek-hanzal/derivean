#pragma once

#include <cstdint>

namespace derivean::render::world {

// Per-draw vertex uniform block indexing one Band B meshlet's vertex range and CompiledStratigraphicShellBlock slot.
struct alignas(16) BreaklineMeshletBatchUniforms {
    std::uint32_t baseVertexOffset = 0U;
    std::uint32_t shellBlockIndex = 0xFFFFFFFFU;
    std::uint32_t reservedZero = 0U;
    std::uint32_t reservedOne = 0U;
};

static_assert(sizeof(BreaklineMeshletBatchUniforms) == 16U);

} // namespace derivean::render::world
