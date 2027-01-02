#pragma once

#include "virtual-terrain-texturing/constant/VirtualTerrainTexturingConstants.hpp"

#include <array>
#include <cstdint>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::virtualTerrainTexturing {

// 16-byte std140 uniform/state block matching VirtualTerrainTexturingUniforms in VirtualTerrainTexturingShared.slang.
struct VirtualTerrainTexturingUniforms {
    glm::vec4 observerChartAndRangeMeters{0.0f, 0.0f, virtualTerrainLevelZeroTexelSizeMeters,
                                          virtualTerrainFarFadeEndMeters};
    glm::vec4 atlasMetricsAndActiveFlag{1.0f / static_cast<float>(virtualTerrainPhysicalAtlasWidthTexels),
                                        1.0f / static_cast<float>(virtualTerrainPhysicalAtlasHeightTexels),
                                        virtualTerrainFarFadeStartMeters, 0.0f};
    std::array<glm::ivec4, virtualTerrainClipmapLevelCount> clipmapMinimumPageAndReserved{};
    std::array<glm::vec4, virtualTerrainClipmapLevelCount> clipmapLevelMetrics{};
    glm::uvec4 frameAndBudgetParameters{0U, 0U, 0U, 0U};
    std::array<glm::vec4, virtualTerrainMaximumInvalidationRegions> invalidationChartCircles{};
};

static_assert(sizeof(VirtualTerrainTexturingUniforms) == 560U);

// Matches VirtualTerrainDirtyPageJob (32 bytes, std140) emitted by AllocateVirtualTerrainPages.comp.slang.
struct VirtualTerrainDirtyPageJob {
    glm::vec4 pageChartOriginAndTexelMeters{0.0f, 0.0f, 0.0f, 0.0f};
    glm::uvec4 physicalTileAndVirtualSlot{0U, 0U, 0U, 0U};
};

static_assert(sizeof(VirtualTerrainDirtyPageJob) == 32U);

// Matches VirtualTerrainCompressedUploadCommits (384 bytes, std140) consumed by PrepareVirtualTerrainPages.comp.slang.
struct VirtualTerrainCompressedUploadCommits {
    std::array<glm::uvec4, virtualTerrainMaximumCompressedUploadCommits> committedPages{};
};

static_assert(sizeof(VirtualTerrainCompressedUploadCommits) == 384U);

// Metadata describing one GPU-compressed BC7 page pair awaiting SDL_UploadToGPUTexture into the physical BC7 atlases.
struct VirtualTerrainPendingCompressedPageDescriptor {
    std::uint32_t physicalTileColumn = 0U;
    std::uint32_t physicalTileRow = 0U;
    std::uint32_t virtualSlotIndex = 0U;
    std::uint32_t jobFrameIndex = 0U;
};

// Pending world-space regional dirty invalidation sphere in anchor-relative meters.
struct VirtualTerrainInvalidationRegion {
    glm::vec3 centerAnchorMeters{0.0f, 0.0f, 0.0f};
    float radiusMeters = 0.0f;
};

} // namespace derivean::render::virtualTerrainTexturing
