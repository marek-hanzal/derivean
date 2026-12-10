#pragma once

#include "thermal-globe/schema/GlobeDelaunayTriangleRecord.hpp"
#include "thermal-globe/schema/GlobeHierarchyNodeRecord.hpp"
#include "thermal-globe/schema/GlobeVoronoiCellRecord.hpp"

#include <array>
#include <glm/vec4.hpp>
#include <vector>

namespace derivean::render::world {

struct PackedGlobeVoronoiTopology {
    std::vector<GlobeVoronoiCellRecord> cells;
    std::vector<GlobeDelaunayTriangleRecord> triangles;
    std::vector<GlobeHierarchyNodeRecord> hierarchyNodes;
    std::array<glm::uvec4, 5U> rootHierarchyNodeIndices{};
};

} // namespace derivean::render::world
