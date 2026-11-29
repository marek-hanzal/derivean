#include "weather/fn/VolcanoFx.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

namespace derivean::render {
namespace {

glm::vec3 relative(const Position& p, const CameraMatrices& camera) {
    return {float(p[0] - camera.renderOrigin[0]), float(p[1] - camera.renderOrigin[1]),
            float(p[2] - camera.renderOrigin[2])};
}

// The engine reports sensible heat. Use an effective visible share of 0.2% and
// scale 1 kW/m² to about two scene irradiance units, matching daylight in SkyLight.
constexpr double VisibleIrradiance = 0.002 * (2.0 / 1000.0) / (4.0 * std::numbers::pi);

float curvedY(glm::vec3 p, glm::vec3 eye, float radius) {
    if (radius <= 1000.0f) return p.y;
    const glm::vec2 dx{p.x - eye.x, p.z - eye.z};
    const float d2 = glm::dot(dx, dx);
    return p.y - d2 / (radius + std::sqrt(radius * radius + d2));
}

} // namespace

VolcanoGpu volcanoGpu(const GeodynamicFrame& event, const CameraMatrices& camera) {
    VolcanoGpu out{};
    const glm::vec2 wind{float(event.eruptionWindX), float(event.eruptionWindZ)};
    const float windSpeed = glm::length(wind);
    const glm::vec2 ashDirection = windSpeed > 0.3f ? wind / windSpeed : glm::vec2(0.0f);
    glm::vec2 topOffset(0.0f);
    if (event.eruptionVisible) {
        const float height = float(std::max(event.eruptionHeightM, 0.0));
        out.vent = glm::vec4(relative(event.eruptionPos, camera),
                            float(std::max(event.eruptionVentRadiusM, 1.0)));
        const double stemTau = std::clamp(0.8 + event.eruptionVei * 1.8, 1.0, 12.0)
                             * std::clamp(event.eruptionFeedFraction, 0.0, 1.0);
        out.column = glm::vec4(height, float(stemTau),
                               float(std::max(event.eruptionVentTemperatureK, 0.0)),
                               float(std::max(event.eruptionHeatPowerW, 0.0) * VisibleIrradiance));
        out.blast = glm::vec4(float(std::max(event.eruptionBlastRadiusM, 0.0)),
                              float(std::clamp(event.eruptionBlastStrength, 0.0, 1.0)),
                              float(std::clamp(event.eruptionRiseBaseM, 0.0, double(height))),
                              event.eruptionCloudSharesSource ? 1.0f : 0.0f);
        // The stem bends progressively, and reaches the upwelling center of the attached umbrella.
        topOffset = wind * (height / 55.0f);
        if (event.eruptionRadiusM > 0.0 && event.eruptionUmbrellaTau > 0.0) {
            const float heightFraction = std::clamp(float(event.eruptionUmbrellaHeightM) / std::max(height, 1.0f), 0.3f, 1.0f);
            const glm::vec3 umbrella = relative(event.eruptionUmbrellaPos, camera);
            const glm::vec2 neutralOffset{umbrella.x - out.vent.x, umbrella.z - out.vent.z};
            topOffset = neutralOffset / (heightFraction * (0.4f + 0.6f * heightFraction));
            out.umbrella = glm::vec4(umbrella, float(event.eruptionRadiusM));
            out.optics.x = float(std::max(event.eruptionUmbrellaThicknessM * 0.5, 1.0));
            out.optics.y = float(event.eruptionUmbrellaTau);
        }
    }
    if (event.eruptionCloudRadiusM > 0.0 && event.eruptionCloudTau > 0.0) {
        out.cloud = glm::vec4(relative(event.eruptionCloudPos, camera), float(event.eruptionCloudRadiusM));
        out.optics.z = float(std::max(event.eruptionCloudThicknessM * 0.5, 1.0));
        out.optics.w = float(event.eruptionCloudTau);
    }
    out.bend = glm::vec4(topOffset, ashDirection);
    return out;
}

std::optional<SDL_Rect> volcanoScissor(const VolcanoGpu& volcano, const CameraMatrices& camera,
                                      float planetRadius, int width, int height) {
    const float inf = std::numeric_limits<float>::infinity();
    glm::vec2 lo(inf), hi(-inf);
    const auto projectBox = [&](glm::vec3 first, glm::vec3 last) {
        glm::vec2 boxLo(inf), boxHi(-inf);
        int forwardCorners = 0;
        for (int i = 0; i < 8; ++i) {
            const glm::vec4 p = camera.viewProj * glm::vec4(
                (i & 1) ? first.x : last.x, (i & 2) ? first.y : last.y, (i & 4) ? first.z : last.z, 1.0f);
            if (p.w <= camera.nearPlane) continue;
            ++forwardCorners;
            const glm::vec2 screen = glm::vec2(p) / p.w;
            boxLo = glm::min(boxLo, screen);
            boxHi = glm::max(boxHi, screen);
        }
        if (forwardCorners == 0) return;
        if (forwardCorners != 8) {
            boxLo = glm::vec2(-1.0f);
            boxHi = glm::vec2(1.0f);
        }
        lo = glm::min(lo, boxLo);
        hi = glm::max(hi, boxHi);
    };
    const auto projectBody = [&](glm::vec4 body, float yHalf, float xzPad) {
        glm::vec3 center(body);
        center.y = curvedY(center, camera.eyeRender, planetRadius);
        const glm::vec3 half(body.w * xzPad, yHalf * 1.22f, body.w * xzPad);
        projectBox(center - half, center + half);
    };

    const float h = volcano.column.x;
    const float ventRadius = volcano.vent.w;
    glm::vec3 vent(volcano.vent);
    vent.y = curvedY(vent, camera.eyeRender, planetRadius);
    if (h > 0.0f && volcano.column.y > 0.001f) {
        // Deliberately conservative; the fragment shader tightens this envelope per ray.
        const float r = 2.30f * ventRadius + 0.16f * h + 0.21f * volcano.umbrella.w;
        const glm::vec3 offset(volcano.bend.x, 0.0f, volcano.bend.y);
        const float base = volcano.blast.z - 0.20f * ventRadius;
        projectBox(vent + glm::min(offset, glm::vec3(0.0f)) + glm::vec3(-r, base, -r),
                   vent + glm::max(offset, glm::vec3(0.0f)) + glm::vec3(r, h, r));
    }
    if (volcano.optics.y > 0.001f) projectBody(volcano.umbrella, volcano.optics.x, 1.72f);
    if (volcano.optics.w > 0.001f) projectBody(volcano.cloud, volcano.optics.z, 1.72f);
    if (volcano.blast.y > 0.001f && volcano.blast.x > 0.0f) {
        const float r = 1.22f * volcano.blast.x;
        const float bh = std::max(volcano.blast.x * 0.28f, 1.0f);
        projectBox(vent - glm::vec3(r, bh * 0.60f, r), vent + glm::vec3(r, bh * 1.84f, r));
    }
    if (lo.x > 1.0f || lo.y > 1.0f || hi.x < -1.0f || hi.y < -1.0f) return std::nullopt;

    const auto pixel = [](float norm, int extent) { return (std::clamp(norm, -1.0f, 1.0f) * 0.5f + 0.5f) * extent; };
    const int x0 = std::max(0, int(std::floor(pixel(lo.x, width))) - 2);
    const int x1 = std::min(width, int(std::ceil(pixel(hi.x, width))) + 2);
    const int y0 = std::max(0, int(std::floor(pixel(-hi.y, height))) - 2);
    const int y1 = std::min(height, int(std::ceil(pixel(-lo.y, height))) + 2);
    return SDL_Rect{x0, y0, x1 - x0, y1 - y0};
}

} // namespace derivean::render
