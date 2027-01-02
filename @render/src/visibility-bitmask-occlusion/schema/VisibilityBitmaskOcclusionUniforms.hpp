#pragma once

#include <cstdint>
#include <glm/mat4x4.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::visibilityBitmaskOcclusion {

// 160-byte std140 uniform block synced 1:1 with VisibilityBitmaskOcclusionCommon.slang.
struct alignas(16) VisibilityBitmaskOcclusionUniforms {
    glm::mat4 previousViewProjection{1.0f};
    glm::vec4 eyeDeltaAndWorldRadiusMeters{0.0f, 0.0f, 0.0f, 2.6f};
    glm::vec4 thicknessAndBounceParameters{0.82f, 0.055f, 0.65f, 6.0f};
    glm::vec4 fadeAndScreenRadiusParameters{68.0f, 108.0f, 4.0f, 0.18f};
    glm::vec4 previousColorBoundsTextureCoordinate{0.0f, 0.0f, 1.0f, 1.0f};
    glm::vec4 previousViewportOriginAndExtentCoordinate{0.0f, 0.0f, 1.0f, 1.0f};
    glm::uvec4 flagsAndHierarchyInfo{0U, 0U, 0U, 0U};
};

static_assert(sizeof(VisibilityBitmaskOcclusionUniforms) == 160U);
static_assert(alignof(VisibilityBitmaskOcclusionUniforms) == 16U);

// 16-byte std140 uniform block synced 1:1 with FilterVisibilityBitmaskOcclusion.comp.slang.
struct alignas(16) VisibilityBitmaskFilterUniforms {
    glm::vec4 bilateralParameters{0.025f, 0.04f, 1.0f, 0.0f};
};

static_assert(sizeof(VisibilityBitmaskFilterUniforms) == 16U);
static_assert(alignof(VisibilityBitmaskFilterUniforms) == 16U);

} // namespace derivean::render::visibilityBitmaskOcclusion
