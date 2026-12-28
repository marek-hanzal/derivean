#pragma once

#include "breakline-meshlets/schema/SymmetricQuadricMatrix.hpp"

#include <array>
#include <cstdint>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::breaklineMeshlets {

// Mutable flat-array mesh topology and Garland and Heckbert (1997) quadric state used internally during Band B
// breakline-aligned edge contraction.
struct SimplificationMeshState {
    glm::dvec3 tileReferenceCenterMeters{};
    std::vector<glm::dvec3> vertexPositionsMeters;
    std::vector<glm::dvec3> initialVertexPositionsMeters;
    std::vector<SymmetricQuadricMatrix> vertexQuadrics;
    std::vector<std::uint8_t> vertexFeatureMask;
    std::vector<std::uint8_t> vertexBoundaryMask;
    std::vector<std::uint32_t> vertexBreaklineChainIdentifier;
    std::vector<std::uint32_t> vertexGeneration;
    std::vector<std::uint8_t> vertexAliveFlags;
    std::vector<std::vector<std::uint32_t>> vertexIncidentTriangles;

    std::vector<std::array<std::uint32_t, 3>> triangleVertices;
    std::vector<std::uint8_t> triangleAliveFlags;
    std::uint32_t initialTriangleCount = 0U;
    std::uint32_t aliveTriangleCount = 0U;
};

} // namespace derivean::engine::breaklineMeshlets
