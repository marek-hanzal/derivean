#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::world {

// Matches HdrBloomCommon.slang byte-for-byte.
struct alignas(16) HdrBloomDownsampleUniforms {
    glm::vec4 texelSizeAndFlags{};
    glm::vec4 thresholdAndKnee{};
};

struct alignas(16) HdrBloomUpsampleUniforms {
    glm::vec4 texelSizeAndWeights{};
};

struct alignas(16) HdrBloomCompositeUniforms {
    glm::vec4 bloomParameters{};
};

static_assert(sizeof(HdrBloomDownsampleUniforms) == 32U);
static_assert(sizeof(HdrBloomUpsampleUniforms) == 16U);
static_assert(sizeof(HdrBloomCompositeUniforms) == 16U);

} // namespace derivean::render::world
