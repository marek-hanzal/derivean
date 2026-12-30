#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::world {

// Matches HdrBloomCommon.slang byte-for-byte.
struct alignas(16) HdrBloomDownsampleUniforms {
    glm::vec4 inverseDestinationAndFlags{};
    glm::vec4 thresholdAndKnee{};
    glm::uvec4 destinationDimensions{};
};

struct alignas(16) HdrBloomUpsampleUniforms {
    glm::vec4 inverseDestinationAndScatterWeight{};
    glm::uvec4 destinationDimensions{};
};

struct alignas(16) HdrBloomCompositeUniforms {
    glm::vec4 bloomParameters{};
    glm::vec4 inverseSceneDimensionsAndReserved{};
    glm::vec4 activeViewportCoordinateBounds{};
};

static_assert(sizeof(HdrBloomDownsampleUniforms) == 48U);
static_assert(sizeof(HdrBloomUpsampleUniforms) == 32U);
static_assert(sizeof(HdrBloomCompositeUniforms) == 48U);

} // namespace derivean::render::world
