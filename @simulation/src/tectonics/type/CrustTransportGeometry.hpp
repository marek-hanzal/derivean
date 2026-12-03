#pragma once

#include "grid/type/IcoGrid.hpp"

#include <array>
#include <cstdint>
#include <memory>
#include <vector>

namespace derivean::tectonics {

struct CrustTransportGeometry {
    struct Tangent {
        double x{}, y{};
    };
    struct Face {
        Tangent weight;
        Tangent centre;
        Tangent outwardPerM;
    };

    std::shared_ptr<const grid::IcoGrid> grid;
    std::vector<std::array<Face, 6>> cells;
    std::vector<double> invArea;
    std::vector<uint8_t> leftMask; // bit k set iff edges[cellEdges[i][k]].left == i
};
static_assert(sizeof(CrustTransportGeometry::Face) == 48);

} // namespace derivean::tectonics
