#pragma once

#include <array>
#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::render::world {

struct SurfaceCullUniforms {
    std::array<glm::vec4, 6> frustumPlanes{};
    glm::vec4 domainSpacingsMeters{0.125f, 1.0f, 8.0f, 64.0f};
    glm::vec4 domainReferenceDepthsMeters{4.0f, 16.0f, 64.0f, 256.0f};
    glm::vec4 domainQuantizationMeters{0.0078125f, 0.0625f, 0.125f, 0.25f};
    glm::vec4 domainSealDropsMeters{2.0f, 8.0f, 32.0f, 128.0f};
    glm::vec4 domainRemainderEastMeters{0.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 domainRemainderNorthMeters{0.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 cameraPositionAndPlanetRadius{0.0f, 2.0f, 0.0f, 6371000.0f};
    glm::uvec4 rigidSurfaceMaterialSlots{0U};
    glm::vec4 shadowLightDirectionAndMode{0.0f}; // xyz = direction toward the light, w = shadow pass
    std::uint32_t maximumQuadCapacity = 2000000U;
    float planetReferenceFluidDepthMeters = 2000.0f;
    std::uint32_t horizonSeamTriangleCount = 0U;
    std::uint32_t reservedPadding2 = 0U;
};

} // namespace derivean::render::world
