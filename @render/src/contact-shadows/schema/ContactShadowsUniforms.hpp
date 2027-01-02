#pragma once

#include <glm/mat4x4.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::contactShadows {

// Matches ContactShadowsUniforms in ContactShadowsCommon.slang byte-for-byte.
struct alignas(16) ContactShadowsUniforms {
    glm::mat4 viewProjection{1.0f};
    glm::vec4 sunDirectionAndFadeEndMeters{0.0f, 1.0f, 0.0f, 64.0f};
    glm::vec4 contactShadowParameters{0.065f, 0.055f, 1.50f, 3.0f};
    glm::vec4 radialUpAndSunHorizonFactor{0.0f, 1.0f, 0.0f, 1.0f};
};

static_assert(sizeof(ContactShadowsUniforms) == 112U);

} // namespace derivean::render::contactShadows
