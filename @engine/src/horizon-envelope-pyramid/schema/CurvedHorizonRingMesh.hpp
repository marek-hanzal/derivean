#pragma once

#include <cstdint>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::horizonEnvelopePyramid {

// Watertight Band C curved spherical horizon ring mesh spanning from the 60 km Band B boundary to 220+ km.
struct CurvedHorizonRingMesh {
    std::vector<glm::vec3> vertexPositionsMeters;
    std::vector<glm::vec3> vertexNormalsUnit;
    std::vector<float> uncurvedEnvelopeElevationsMeters;
    std::vector<std::uint32_t> triangleIndices;
    std::uint32_t innerBoundaryVertexCount = 0U;
};

} // namespace derivean::engine::horizonEnvelopePyramid
