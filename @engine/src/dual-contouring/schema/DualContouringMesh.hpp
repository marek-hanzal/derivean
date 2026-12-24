#pragma once

#include "dual-contouring/schema/DualContouringVertex.hpp"

#include <cstdint>
#include <vector>

namespace derivean::engine::dualContouring {

struct DualContouringMesh {
    std::vector<DualContouringVertex> vertices;
    std::vector<std::uint32_t> triangleIndices;
    std::uint32_t dualCellVertexCount = 0U;
    std::uint32_t emittedQuadCount = 0U;
    std::uint32_t clampedCellCount = 0U;
};

} // namespace derivean::engine::dualContouring
