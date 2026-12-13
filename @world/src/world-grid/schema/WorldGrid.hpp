#pragma once

#include "world-grid/constant/Resolution.hpp"
#include "world-vector/schema/Vector3Double.hpp"

#include <array>
#include <memory>
#include <vector>

namespace derivean::world {

struct TerrainStencil;

// Surface arrays are projections of the same volume geometry, indexed by panel, row and column.
struct WorldGrid {
    std::uint32_t panelWidth{};
    std::uint32_t totalCellCount{};
    double planetRadiusMeters{};
    double outerRadiusMeters{};
    double centerHalfWidthMeters{};
    std::uint32_t transitionIntervals{};
    std::vector<double> sphericalRadiiMeters;
    double totalSurfaceAreaSquareMeters{};
    std::vector<Vector3Double> cellDirections;
    std::vector<std::array<Vector3Double, 4>> cellPolygonCornerDirections;
    std::vector<Vector3Double> cellNormalIntegrals;
    std::vector<double> cellAreasSquareMeters;
    std::shared_ptr<const TerrainStencil> terrainStencil{};
};

} // namespace derivean::world
