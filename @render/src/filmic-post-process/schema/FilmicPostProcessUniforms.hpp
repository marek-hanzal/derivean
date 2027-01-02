#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::filmicPostProcess {

// All structures below match FilmicPostProcessCommon.slang byte-for-byte.
struct alignas(16) LuminanceHistogramBuildUniforms {
    glm::uvec4 viewportOriginAndExtent{};
    glm::vec4 logLuminanceRangeAndInverseDimensions{};
    glm::uvec4 samplingDimensionsAndStride{};
};

struct alignas(16) EyeAdaptationResolveUniforms {
    glm::vec4 logLuminanceAndPercentiles{};
    glm::vec4 adaptationTimingAndKey{};
    glm::vec4 exposureLimitsAndFlags{};
};

struct alignas(16) EyeAdaptationStateRecord {
    float adaptedExposureScale = 1.0f;
    float targetExposureScale = 1.0f;
    float filteredMeanLuminance = 0.22f;
    float initializedFlag = 0.0f;
};

struct alignas(16) DualKawaseDownsampleUniforms {
    glm::vec4 inverseDestinationAndFlags{};
    glm::vec4 thresholdAndKnee{};
    glm::uvec4 destinationDimensionsAndFlags{};
    glm::vec4 exposureParameters{};
    glm::vec4 validSourceCoordinateBounds{};
};

struct alignas(16) DualKawaseUpsampleUniforms {
    glm::vec4 inverseDestinationAndScatterWeight{};
    glm::uvec4 destinationDimensions{};
    glm::vec4 validSourceCoordinateBounds{};
};

struct alignas(16) FilmicDisplayLookupBakeUniforms {
    glm::uvec4 lookupParameters{};
};

struct alignas(16) FilmicCompositeUniforms {
    glm::vec4 bloomAndGlareParameters{};
    glm::vec4 thresholdAndKnee{};
    glm::vec4 normalizationAndFlags{};
    glm::vec4 activeViewportCoordinateBounds{};
    glm::vec4 displayLuminanceParameters{};
    glm::uvec4 displayOutputFlags{};
};

static_assert(sizeof(LuminanceHistogramBuildUniforms) == 48U);
static_assert(sizeof(EyeAdaptationResolveUniforms) == 48U);
static_assert(sizeof(EyeAdaptationStateRecord) == 16U);
static_assert(sizeof(DualKawaseDownsampleUniforms) == 80U);
static_assert(sizeof(DualKawaseUpsampleUniforms) == 48U);
static_assert(sizeof(FilmicDisplayLookupBakeUniforms) == 16U);
static_assert(sizeof(FilmicCompositeUniforms) == 96U);

} // namespace derivean::render::filmicPostProcess
