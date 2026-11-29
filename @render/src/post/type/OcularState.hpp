#pragma once

#include "camera/type/Camera.hpp"
#include "sky/fn/SkyLight.hpp"
#include "sky/type/GpuUniforms.hpp"

#include <array>

namespace derivean::render {

struct BleachSpot {
    float u{0.5f};
    float v{0.5f};
    float strength{0.0f};
    float age{0.0f};
};

// Physiological ocular state for progressive blinding squint and 6-spot multi-dot retinal photobleaching.
struct OcularState {
    float squint{0.0f};
    std::array<BleachSpot, 6> spots{};
};

void updateOcularState(OcularState& state, const CameraMatrices& cam, const SkyLightResult& sky,
                       float dt, bool underwater, ComposeUniforms& outUniforms, uint32_t width, uint32_t height);

} // namespace derivean::render
