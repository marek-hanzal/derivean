#pragma once

#include "breakline-meshlets/schema/SymmetricQuadricMatrix.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::breaklineMeshlets {

// Small-buffer-optimized incident triangle list storing up to 8 triangle indices inline (regular grid vertices have
// valence 6), eliminating 289 per-vertex heap allocations per Band B meshlet compile.
struct VertexIncidentTriangleList {
    static constexpr std::size_t inlineCapacity = 8U;

    std::array<std::uint32_t, inlineCapacity> inlineTriangles{};
    std::vector<std::uint32_t> overflowTriangles{};
    std::uint32_t count = 0U;

    void clear() noexcept {
        count = 0U;
        overflowTriangles.clear();
    }

    void pushBack(std::uint32_t triangleIndex) {
        if (count < inlineCapacity) {
            inlineTriangles[count++] = triangleIndex;
            return;
        }
        overflowTriangles.push_back(triangleIndex);
        ++count;
    }

    template <typename Visitor> void forEach(Visitor&& visitor) const {
        const std::size_t inlineCount = std::min<std::size_t>(count, inlineCapacity);
        for (std::size_t index = 0U; index < inlineCount; ++index) {
            visitor(inlineTriangles[index]);
        }
        for (const std::uint32_t triangleIndex : overflowTriangles) {
            visitor(triangleIndex);
        }
    }

    void removeDeadTriangles(const std::vector<std::uint8_t>& triangleAliveFlags) noexcept {
        std::size_t writeInline = 0U;
        const std::size_t oldInlineCount = std::min<std::size_t>(count, inlineCapacity);
        for (std::size_t index = 0U; index < oldInlineCount; ++index) {
            const std::uint32_t triangleIndex = inlineTriangles[index];
            if (triangleAliveFlags[triangleIndex] != 0U) {
                inlineTriangles[writeInline++] = triangleIndex;
            }
        }
        std::size_t writeOverflow = 0U;
        for (const std::uint32_t triangleIndex : overflowTriangles) {
            if (triangleAliveFlags[triangleIndex] == 0U) {
                continue;
            }
            if (writeInline < inlineCapacity) {
                inlineTriangles[writeInline++] = triangleIndex;
            } else {
                overflowTriangles[writeOverflow++] = triangleIndex;
            }
        }
        while (overflowTriangles.size() > writeOverflow) {
            overflowTriangles.pop_back();
        }
        count = static_cast<std::uint32_t>(writeInline + writeOverflow);
    }
};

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
    std::vector<VertexIncidentTriangleList> vertexIncidentTriangles;

    std::vector<std::array<std::uint32_t, 3>> triangleVertices;
    std::vector<std::uint8_t> triangleAliveFlags;
    std::uint32_t initialTriangleCount = 0U;
    std::uint32_t aliveTriangleCount = 0U;
};

} // namespace derivean::engine::breaklineMeshlets
