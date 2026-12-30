#pragma once

#include <cstdint>

namespace derivean::render::visibilityBuffer {

// Compact 16-byte std140 per-draw metadata record read by hardware visibility resolve compute shaders to decode
// vertex/instance and index offsets plus channel/category identifiers without CPU/GPU drift.
struct alignas(16) VisibilityDrawRecord {
    std::uint32_t firstVertexOrInstanceOffset = 0U;
    std::uint32_t firstIndexOffset = 0U;
    std::uint32_t channelAndCategoryCode = 0U;
    std::uint32_t reservedPadding = 0U;
};

static_assert(sizeof(VisibilityDrawRecord) == 16U);
static_assert(alignof(VisibilityDrawRecord) == 16U);

// Per-draw vertex uniform block pushed during Pass A hardware visibility rasterization (16-byte std140 aligned).
struct alignas(16) VisibilityDrawPushUniforms {
    std::uint32_t packedChannelAndDrawHeader = 0U;
    std::uint32_t firstVertexOrInstanceOffset = 0U;
    std::uint32_t categoryCodeOrPrimitiveBits = 0U;
    std::uint32_t reservedPadding = 0U;
};

static_assert(sizeof(VisibilityDrawPushUniforms) == 16U);
static_assert(alignof(VisibilityDrawPushUniforms) == 16U);

} // namespace derivean::render::visibilityBuffer
