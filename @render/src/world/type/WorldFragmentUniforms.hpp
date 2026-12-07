#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::world {

struct WorldFragmentUniforms {
    glm::vec4 viewFlags{0.0f, 0.0f, 0.0f, 0.0f}; // x = isOrbitalGlobe [0/1], y = isSurfaceHorizon [0/1], z = domain3ClipHalfSpanMeters
    glm::vec4 shadingDirection{0.4f, 0.85f, 0.35f, 0.0f};
    glm::vec4 horizonClipCenter{0.0f, 0.0f, 0.0f, 0.0f}; // xy = (-remEast3, -remNorth3) center of translated D3 footprint
    glm::vec4 grainOriginMeters{0.0f, 0.0f, 0.0f, 0.0f}; // xy = wrapped anchor world (east, north) m for locked per-voxel grain
};

} // namespace derivean::render::world
