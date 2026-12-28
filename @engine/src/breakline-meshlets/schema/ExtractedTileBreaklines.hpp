#pragma once

#include <cstdint>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::breaklineMeshlets {

// Per-grid-node breakline annotations and safe sub-cell snapped coordinates produced prior to Band B triangulation.
struct ExtractedTileBreaklines {
    std::vector<glm::dvec3> vertexPositionsMeters;
    std::vector<std::uint8_t> vertexFeatureMask;
    std::vector<std::uint32_t> vertexBreaklineChainIdentifier;
    std::vector<double> vertexPenaltyWeight;
};

} // namespace derivean::engine::breaklineMeshlets
