#pragma once

#include <glm/mat4x4.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::world {

struct alignas(16) OrbitalPlayerMarkerUniforms {
    glm::mat4 viewProjectionMatrix{1.0f};
    glm::vec4 playerDirectionAndDisplayScale{0.0f};
    glm::vec4 playerHeading{0.0f};
    glm::vec4 radiusReferenceDepthAndReliefScale{0.0f};
    glm::vec4 cameraPosition{0.0f};
    glm::uvec4 triangleFirstVertexAndSubdivision{0U};
    glm::uvec4 viewportSizeAndBoundsCount{0U};
};
static_assert(sizeof(OrbitalPlayerMarkerUniforms) == 160U);

} // namespace derivean::render::world
