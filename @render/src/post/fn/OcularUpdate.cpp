#include "post/type/OcularState.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::render {

void updateOcularState(OcularState& state, const CameraMatrices& cam, const SkyLightResult& sky,
                       float dt, bool underwater, ComposeUniforms& out, uint32_t width, uint32_t height) {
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
    const float onScreen = (sunUv.x > 0.02f && sunUv.x < 0.98f && sunUv.y > 0.02f && sunUv.y < 0.98f) ? 1.0f : 0.0f;
    const float glareDrive = underwater ? 0.0f : sky.glareStrength;

    // 1. Progressive eyelid squint (builds up ~1.4 s when staring directly into bright high Sun, opens smoothly in ~1.2 s).
    const float stareAlign = std::clamp((sunCos - 0.87f) / 0.10f, 0.0f, 1.0f);
    const float targetSquint = highSun * stareAlign * onScreen * std::clamp(glareDrive, 0.0f, 1.0f);
    if (targetSquint > state.squint) {
        state.squint = std::min(targetSquint, state.squint + clampedDt * 0.72f);
    } else {
        state.squint = std::max(0.0f, state.squint - clampedDt * 0.85f);
    }

    // 2. 6-spot multi-dot retinal photobleaching pool (independent dots stamped wherever bright Sun hits the retina).
    const float bleachDrive = highSun * onScreen * std::clamp(glareDrive, 0.0f, 1.0f) * std::clamp((sunCos - 0.72f) / 0.25f, 0.0f, 1.0f);
    if (bleachDrive > 0.08f) {
        int matchIdx = -1;
        float bestDist = 0.055f;
        for (int i = 0; i < 6; ++i) {
            if (state.spots[i].strength <= 0.005f) continue;
            const float dx = (state.spots[i].u - sunUv.x) * aspect;
            const float dy = state.spots[i].v - sunUv.y;
            const float d = std::hypot(dx, dy);
            if (d < bestDist) {
                bestDist = d;
                matchIdx = i;
            }
        }
        if (matchIdx < 0) {
            int weakest = 0;
            for (int i = 1; i < 6; ++i) {
                if (state.spots[i].strength < state.spots[weakest].strength) weakest = i;
            }
            matchIdx = weakest;
            state.spots[matchIdx] = {sunUv.x, sunUv.y, 0.0f, 0.0f};
        }
        auto& sp = state.spots[matchIdx];
        sp.u = glm::mix(sp.u, sunUv.x, std::min(1.0f, clampedDt * 6.0f));
        sp.v = glm::mix(sp.v, sunUv.y, std::min(1.0f, clampedDt * 6.0f));
        sp.strength = std::min(1.0f, sp.strength + clampedDt * 1.35f * bleachDrive);
        sp.age = 0.0f;
    }

    float maxBleach = 0.0f;
    for (int i = 0; i < 6; ++i) {
        auto& sp = state.spots[i];
        if (sp.strength > 0.001f) {
            sp.age += clampedDt;
            sp.strength *= std::exp(-clampedDt / 6.5f);
            if (sp.strength < 0.003f) sp.strength = 0.0f;
            maxBleach = std::max(maxBleach, sp.strength);
        }
        out.bleach[i] = glm::vec4(sp.u, sp.v, sp.strength, sp.age);
    }

    out.sunScreen = glm::vec4(sunUv.x, sunUv.y, sunCos, glareDrive);
    out.ocularState = glm::vec4(state.squint, maxBleach, sky.exposure, aspect);
    out.sunColorAndSize = glm::vec4(sky.directSunColor, 0.0f);
    out.screenSize = glm::vec4(float(width), float(height), underwater ? 1.0f : 0.0f, 0.0f);
}

} // namespace derivean::render
