#pragma once

#include "camera/type/Camera.hpp"
#include "sky/fn/SkyLight.hpp"
#include "sky/type/GpuUniforms.hpp"

#include <array>

namespace derivean::render {

// Physiological ocular state for progressive blinding eyelid squint.
struct OcularState {
    float squint{0.0f};
};

void updateOcularState(OcularState& state, const CameraMatrices& cam, const SkyLightResult& sky,
                       float dt, bool underwater, float sunCloudTrans,
                       ComposeUniforms& outUniforms, uint32_t width, uint32_t height);

} // namespace derivean::render
