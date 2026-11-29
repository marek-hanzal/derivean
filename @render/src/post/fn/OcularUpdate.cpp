#include "post/type/OcularState.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::render {

void updateOcularState(OcularState& state, const CameraMatrices& cam, const SkyLightResult& sky,
                       float dt, bool underwater, float sunCloudTrans,
                       ComposeUniforms& out, uint32_t width, uint32_t height) {
    const float clampedDt = std::clamp(dt, 0.0f, 0.1f);
    const glm::vec3 sunDir = sky.apparentSunDir;
    const float sunCos = glm::dot(sunDir, cam.forward);

    glm::vec2 sunUv(-10.0f, -10.0f);
    if (sunCos > 0.05f) {
        const glm::vec4 clip = cam.viewProjRotOnly * glm::vec4(sunDir, 1.0f);
        if (clip.w > 1e-5f) {
            const glm::vec2 ndc = glm::vec2(clip.x, clip.y) / clip.w;
            sunUv = glm::vec2(ndc.x * 0.5f + 0.5f, 0.5f - ndc.y * 0.5f);
        }
    }

    const float aspect = float(std::max(width, 1u)) / float(std::max(height, 1u));
    const float highSun = std::clamp((sunDir.y - 0.14f) / 0.24f, 0.0f, 1.0f);
    const auto edgeRamp = [](float u) {
        const float d = std::min(u, 1.0f - u);
        const float t = std::clamp(d / 0.06f, 0.0f, 1.0f);
        return t * t * (3.0f - 2.0f * t);
    };
    const float onScreen = edgeRamp(sunUv.x) * edgeRamp(sunUv.y);
    const float glareDrive = underwater ? 0.0f : sky.glareStrength;
    // Smooth overcast suppression (thick overcast keeps eyelids open; broken/partly cloudy allows steady squint).
    const float ct = std::clamp((sunCloudTrans - 0.08f) / 0.34f, 0.0f, 1.0f);
    const float cloudOpen = ct * ct * (3.0f - 2.0f * ct);

    // Progressive eyelid squint (builds up ~1.4 s when staring directly into bright high Sun, opens smoothly in ~1.2 s).
    const float stareAlign = std::clamp((sunCos - 0.87f) / 0.10f, 0.0f, 1.0f);
    const float targetSquint = highSun * stareAlign * onScreen * cloudOpen * std::clamp(glareDrive, 0.0f, 1.0f);
    if (targetSquint > state.squint) {
        state.squint = std::min(targetSquint, state.squint + clampedDt * 0.72f);
    } else {
        state.squint = std::max(0.0f, state.squint - clampedDt * 0.85f);
    }

    out.sunScreen = glm::vec4(sunUv.x, sunUv.y, sunCos, glareDrive);
    out.ocularState = glm::vec4(state.squint, 0.0f, sky.exposure, aspect);
    out.sunColorAndSize = glm::vec4(sky.directSunColor, 0.0f);
    out.screenSize = glm::vec4(float(width), float(height), underwater ? 1.0f : 0.0f, 0.0f);
}

} // namespace derivean::render
