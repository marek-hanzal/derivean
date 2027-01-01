#pragma once

#include <glm/vec4.hpp>

namespace derivean::catalog {

// Matches Slang CatalogReferenceGridUniforms (96 bytes, 6 x 16B std140).
struct alignas(16) CatalogReferenceGridUniforms {
    glm::vec4 cameraOriginAndVerticalHalfTangent{0.0f};
    glm::vec4 cameraForwardAndAspectRatio{0.0f};
    glm::vec4 cameraRightUnitAndDomainSpanMeters{0.0f};
    glm::vec4 cameraUpUnitAndPlaneElevationMeters{0.0f};
    glm::vec4 viewportOriginAndSizePixels{0.0f};
    glm::vec4 opacityAndPixelScaleParameters{1.0f, 1.0f, 0.0f, 0.0f};
};

static_assert(sizeof(CatalogReferenceGridUniforms) == 96U);

} // namespace derivean::catalog
