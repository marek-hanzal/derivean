#pragma once

#include <cstdint>

namespace derivean::render::visibilityBuffer {

// Compact 32-byte std140 per-draw metadata record read by hardware visibility resolve compute shaders to decode
// vertex/index offsets, CDLOD geomorphing parameters, and instanced category identifiers without CPU/GPU drift.
struct alignas(16) VisibilityDrawRecord {
    std::uint32_t firstVertexOrInstanceOffset = 0U;
    std::uint32_t firstIndexOffset = 0U;
    std::uint32_t channelAndCategoryCode = 0U;
    float observerAltitudeMeters = 0.0f;
    float morphStartDistanceMeters = 0.0f;
    float morphEndDistanceMeters = 1.0f;
    float observerChartEastMeters = 0.0f;
    float observerChartSouthMeters = 0.0f;
};

static_assert(sizeof(VisibilityDrawRecord) == 32U);
static_assert(alignof(VisibilityDrawRecord) == 16U);

// Per-draw vertex uniform block pushed during Pass A hardware visibility rasterization (16-byte std140 aligned).
struct alignas(16) VisibilityDrawPushUniforms {
    std::uint32_t packedChannelAndDrawHeader = 0U;
    std::uint32_t firstVertexOrInstanceOffset = 0U;
    std::uint32_t categoryCodeOrPrimitiveBits = 0U;
    float observerAltitudeMeters = 0.0f;
    float morphStartDistanceMeters = 0.0f;
    float morphEndDistanceMeters = 1.0f;
    float observerChartEastMeters = 0.0f;
    float observerChartSouthMeters = 0.0f;
};

static_assert(sizeof(VisibilityDrawPushUniforms) == 32U);
static_assert(alignof(VisibilityDrawPushUniforms) == 16U);

} // namespace derivean::render::visibilityBuffer
