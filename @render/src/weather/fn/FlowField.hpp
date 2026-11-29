#pragma once

#include "game/type/Frame.hpp"

#include <glm/glm.hpp>

#include <span>

namespace derivean::render {

struct alignas(16) LavaTile {
    glm::vec4 floorAndRadius;
    glm::vec4 depthAndVelocity;
    glm::vec4 top;
    glm::vec4 surfaceTemperature;
    glm::vec4 interior; // x = core K, y = base K, z = exposed side mask, w = bank corner mask
};
static_assert(sizeof(LavaTile) == 80);

struct SurfaceGrid {
    Position origin{};
    uint32_t width{}, height{};
    float cell{}, low{}, depth{};
    bool clipsFootprints{};
    glm::vec2 velocity{};
    std::vector<float> pixels; // physical state layer, then native-cell centre offset and radius
};

struct SurfaceFlows {
    Position lavaOrigin{};
    std::vector<LavaTile> lava;
    std::vector<LavaLightPatch> lavaLights;
    SurfaceGrid melt, current;
};

SurfaceFlows surfaceFlows(std::span<const VolcanicFlowCell> flow);

} // namespace derivean::render
