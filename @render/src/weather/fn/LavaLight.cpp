#include "weather/fn/LavaLight.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace derivean::render {
namespace {

// Wien form of Planck radiance (NIST SP 250-43, credits/rendering.md). Three
// visible bands are normalized to red at 1450 K.
float visibleMeltBand(double nm, double kelvin) {
    constexpr double RadiationConstantNmK = 1.438776877e7;
    constexpr double ReferenceNm = 625.0;
    constexpr double ReferenceK = 1450.0;
    const double ratio = ReferenceNm / nm;
    return float(ratio * ratio * ratio * ratio * ratio * std::exp(RadiationConstantNmK
                 * (1.0 / (ReferenceNm * ReferenceK) - 1.0 / (nm * kelvin))));
}

struct Candidate {
    glm::vec4 position{};
    float priority{}, kelvin{}, red{};
};

} // namespace

void applyLavaLight(SkyUniforms& sky, const Frame& frame, Position origin, std::span<const LavaLightPatch> flows) {
    sky.lavaLightMeta = {0.0f, frame.primordialTemperatureK, 0.0f, 0.0f};
    std::array<Candidate, MaxLavaLights> brightest{};
    for (auto& candidate : brightest) candidate.priority = 0.003f;
    const auto offer = [&](const Position& surface, float radius, float temperature) {
        if (!(radius > 0.0f && temperature > 800.0f) || !std::isfinite(temperature)) return;
        const glm::vec3 delta{float(surface[0] - frame.eye[0]), float(surface[1] - frame.eye[1]),
                              float(surface[2] - frame.eye[2])};
        const float radiusSquared = radius * radius;
        const float weight = radiusSquared / (glm::dot(delta, delta) + radiusSquared);
        if (!(weight * 15.2f > brightest.back().priority)) return;
        const float red = visibleMeltBand(625.0, temperature);
        const float priority = 3.8f * std::min(red, 4.0f) * weight;
        if (!(priority > brightest.back().priority)) return;
        const Candidate source{{float(surface[0] - origin[0]), float(surface[1] - origin[1]),
                                float(surface[2] - origin[2]), radius}, priority, temperature, red};
        const auto insert = std::lower_bound(brightest.begin(), brightest.end(), priority,
                                             [](const Candidate& candidate, float value) { return candidate.priority > value; });
        std::move_backward(insert, brightest.end() - 1, brightest.end());
        *insert = source;
    };
    for (const auto& patch : frame.primordialLavaLights) offer(patch.surface, patch.radiusM, patch.temperatureK);
    for (const auto& patch : flows) offer(patch.surface, patch.radiusM, patch.temperatureK);

    for (size_t i = 0; i < brightest.size() && brightest[i].position.w > 0.0f; ++i) {
        const auto& source = brightest[i];
        const float scale = 3.8f / std::max(1.0f, source.red / 4.0f);
        sky.lavaLightPosition[i] = source.position;
        sky.lavaLightRadiance[i] = glm::vec4{source.red, visibleMeltBand(550.0, source.kelvin),
                                            visibleMeltBand(470.0, source.kelvin), 0.0f} * scale;
        sky.lavaLightMeta.x += 1.0f;
        const float reach = glm::length(glm::vec3(source.position)) + 6.0f * source.position.w;
        sky.lavaLightMeta.z = std::max(sky.lavaLightMeta.z, reach * reach);
    }
}

} // namespace derivean::render
