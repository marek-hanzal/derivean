#pragma once

#include "breakline-meshlets/schema/BreaklineMeshletVertex.hpp"
#include "breakline-meshlets/schema/CompiledStratigraphicShellBlock.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::engine::breaklineMeshlets {

// Watertight Band B adaptive triangle meshlet whose triangle edges align with explicit relief breaklines and whose
// steep wall triangles reference the authoritative CompiledStratigraphicShellBlock.
struct BreaklineAlignedMeshlet {
    std::vector<BreaklineMeshletVertex> vertices;
    std::vector<std::uint32_t> triangleIndices;
    std::vector<std::array<std::uint32_t, 2>> lockedBreaklineEdges;
    CompiledStratigraphicShellBlock stratigraphicShellBlock{};
    std::uint32_t initialTriangleCount = 0U;
    std::uint32_t finalTriangleCount = 0U;
    std::uint32_t steepWallTriangleCount = 0U;
    double maximumVertexErrorMeters = 0.0;
};

} // namespace derivean::engine::breaklineMeshlets
