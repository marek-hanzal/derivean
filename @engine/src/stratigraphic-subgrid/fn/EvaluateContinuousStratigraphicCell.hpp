#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"
#include "stratigraphic-subgrid/schema/ParentColumnNormalizationScaleTable.hpp"
#include "stratigraphic-subgrid/schema/StratigraphicSubgridCell.hpp"

#include <array>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::stratigraphicSubgrid {

// Evaluates a continuously blended StratigraphicSubgridCell across the 3 Delaunay vertices of a world direction using
// precomputed full-parent-column normalization tables (zero Voronoi-edge discontinuities, zero tile-center shifts).
[[nodiscard]] StratigraphicSubgridCell evaluateContinuousStratigraphicSubgridCell(
    const simulation::planetColumns::PlanetColumns& columns,
    const std::array<const ParentColumnNormalizationScaleTable*, 3U>& vertexScaleTables,
    const std::array<std::uint32_t, 3U>& vertexCellIndices, const std::array<double, 3U>& barycentricWeights,
    const glm::dvec3& worldUnitDirection, const glm::dvec3& continuousLagrangianDirection,
    double referenceElevationMeters, double planetRadiusMeters, std::uint64_t worldSeed) noexcept;

} // namespace derivean::engine::stratigraphicSubgrid
