#pragma once

#include "column-stratigraphy/schema/StratigraphicHorizonUnit.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::stratigraphicSubgrid {

// Disjoint physical mass channels disaggregated conservatively inside every parent column and horizon unit:
// 0 = crystalline silicate remainder (mafic + felsic - coarse - fine), 1 = coarse clastic, 2 = fine clastic,
// 3 = carbonate CO2, 4 = evaporite, 5 = surface iron, 6 = pore fluid.
inline constexpr std::size_t disaggregationChannelCount = 7U;

struct DisaggregationSpatialWeights {
    std::array<double, disaggregationChannelCount> channelWeights{1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
};

// Applies the minimal geodesic spherical rotation taking sourceUnit -> targetUnit to vectorToRotate.
[[nodiscard]] glm::dvec3 applyMinimalSphericalRotation(const glm::dvec3& sourceUnit, const glm::dvec3& targetUnit,
                                                       const glm::dvec3& vectorToRotate) noexcept;

// Maps a world-space unit direction inside parentColumnIndex into its advected Lagrangian material-origin frame
// (columns.impactCraters.cellMaterialOrigin) via exact minimal spherical parallel transport so subgrid facies
// travel coherently with tectonic plates without Eulerian swimming.
[[nodiscard]] glm::dvec3 computeLagrangianSubcellDirection(const simulation::planetColumns::PlanetColumns& columns,
                                                           std::uint32_t parentColumnIndex,
                                                           const glm::dvec3& worldUnitDirection) noexcept;

// Continuously maps a world-space unit direction into the advected Lagrangian material-origin frame via 3-vertex
// Delaunay barycentric blending of per-column spherical parallel transport (zero Voronoi-edge discontinuities, exact
// rigid co-rotation under uniform geodesic plate translation).
[[nodiscard]] glm::dvec3 computeContinuousLagrangianDirection(const simulation::planetColumns::PlanetColumns& columns,
                                                              const std::array<std::uint32_t, 3U>& vertexCellIndices,
                                                              const std::array<double, 3U>& barycentricWeights,
                                                              const glm::dvec3& worldUnitDirection) noexcept;

// Evaluates strictly positive data-driven spatial disaggregation weights for one subcell and horizon unit using
// Lagrangian material-origin coordinates, transport azimuth, localization fraction, and local relief offset.
[[nodiscard]] DisaggregationSpatialWeights evaluateDisaggregatedHorizonWeights(
    const simulation::columnStratigraphy::StratigraphicHorizonUnit& parentUnit,
    const glm::dvec3& lagrangianSubcellDirection, const glm::dvec3& lagrangianColumnOriginDirection,
    double parentColumnCharacteristicRadiusMeters, double planetRadiusMeters, double localElevationOffsetMeters,
    std::uint32_t horizonIndex, std::uint64_t worldSeed) noexcept;

} // namespace derivean::engine::stratigraphicSubgrid
