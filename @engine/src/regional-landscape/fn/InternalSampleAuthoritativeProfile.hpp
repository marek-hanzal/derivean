#pragma once

#include "mesoscale-incision/schema/StratifiedHorizonProfile.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "regional-landscape/service/RegionalLandscapeCache.hpp"
#include "stratigraphic-subgrid/fn/ConvertStratigraphicSubgridToMesoscale.hpp"
#include "stratigraphic-subgrid/fn/EvaluateContinuousStratigraphicCell.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <array>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <memory>

namespace derivean::engine::regionalLandscape::detail {

// Evaluates the planet-anchored #572/#573 StratifiedHorizonProfile directly from PlanetColumns::stratigraphy at
// unitDirection using cached parent-column normalization tables (zero tile-local quantization or mesoscale grid solve).
[[nodiscard]] inline bool evaluatePlanetAnchoredHorizonProfile(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                               const simulation::planetColumns::PlanetColumns& columns,
                                                               const RegionalLandscapeCache& regionalCache,
                                                               double planetRadiusMeters, std::uint64_t planetSeed,
                                                               const glm::dvec3& unitDirection,
                                                               mesoscaleIncision::StratifiedHorizonProfile& profileOut,
                                                               double& macroReferenceElevationMetersOut) {
    profileOut = {};
    macroReferenceElevationMetersOut = 0.0;
    if (grid.totalCellCount == 0U || columns.stratigraphy.columnCount != grid.totalCellCount ||
        columns.stratigraphy.layers.empty()) {
        return false;
    }

    std::uint32_t hintTriangle = std::numeric_limits<std::uint32_t>::max();
    const auto location = world::voronoiSphere::locateDelaunayBarycentricWithHint(
        grid, core::Vector3Double{unitDirection.x, unitDirection.y, unitDirection.z}, hintTriangle);
    double macroElevationMeters = 0.0;
    glm::dvec3 materialOriginSum{0.0, 0.0, 0.0};
    std::array<std::shared_ptr<const stratigraphicSubgrid::ParentColumnNormalizationScaleTable>, 3U> tableHandles{};
    std::array<const stratigraphicSubgrid::ParentColumnNormalizationScaleTable*, 3U> tablePointers{};

    const auto& impactCraters = columns.impactCraters;
    const bool hasMaterialOrigin = impactCraters.cellMaterialOriginX.size() == grid.totalCellCount &&
                                   impactCraters.cellMaterialOriginY.size() == grid.totalCellCount &&
                                   impactCraters.cellMaterialOriginZ.size() == grid.totalCellCount;
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const std::uint32_t cellIndex = location.vertexCellIndices[corner];
        const double weight = location.barycentricWeights[corner];
        macroElevationMeters += weight * columns.elevationMeters[cellIndex];
        tableHandles[corner] = regionalCache.acquireColumnNormalizationScaleTable(cellIndex);
        tablePointers[corner] = tableHandles[corner].get();
        if (hasMaterialOrigin) {
            materialOriginSum += weight * glm::dvec3{static_cast<double>(impactCraters.cellMaterialOriginX[cellIndex]),
                                                     static_cast<double>(impactCraters.cellMaterialOriginY[cellIndex]),
                                                     static_cast<double>(impactCraters.cellMaterialOriginZ[cellIndex])};
        }
    }
    const double originLength = glm::length(materialOriginSum);
    const glm::dvec3 lagrangianOriginDirection =
        (std::isfinite(originLength) && originLength > 1.0e-8) ? (materialOriginSum / originLength) : unitDirection;

    const stratigraphicSubgrid::StratigraphicSubgridCell continuousCell =
        stratigraphicSubgrid::evaluateContinuousStratigraphicSubgridCell(
            columns, tablePointers, location.vertexCellIndices, location.barycentricWeights, unitDirection,
            lagrangianOriginDirection, macroElevationMeters, planetRadiusMeters, planetSeed);
    profileOut =
        stratigraphicSubgrid::convertSubgridCellToHorizonProfile(continuousCell, macroElevationMeters, 0.0, 0.0);
    macroReferenceElevationMetersOut = macroElevationMeters;
    return profileOut.horizonCount > 0U;
}

} // namespace derivean::engine::regionalLandscape::detail
