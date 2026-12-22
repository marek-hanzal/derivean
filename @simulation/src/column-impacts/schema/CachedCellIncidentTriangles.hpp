#pragma once

#include <cstdint>
#include <vector>

namespace derivean::simulation::columnImpacts::detail {

struct CachedCellIncidentTriangles {
    std::vector<std::uint32_t> cellIncidentTriangleIndex;
};

} // namespace derivean::simulation::columnImpacts::detail
