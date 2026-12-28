#pragma once

#include "column-stratigraphy/schema/StratigraphicHorizonUnit.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "stratigraphic-subgrid/constant/StratigraphicSubgridConstants.hpp"
#include "stratigraphic-subgrid/schema/ParentColumnNormalizationScaleTable.hpp"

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

// Precomputed per-(parentColumn, horizonUnit) Lagrangian tangent frame, transport azimuth trig, and 6 spherical
// modulation wave vectors/phases eliminating 18 trig/sqrt calls per subcell evaluation (0-ULP bitwise identical).
struct PreparedHorizonDisaggregationBasis {
    glm::dvec3 eastUnit{1.0, 0.0, 0.0};
    glm::dvec3 northUnit{0.0, 1.0, 0.0};
    glm::dvec3 upUnit{0.0, 0.0, 1.0};
    double safeRadiusMeters = 10'000.0;
    double safeColumnRadiusMeters = 1'000.0;
    double cosineSourceAzimuth = 1.0;
    double sineSourceAzimuth = 0.0;
    double localization = 0.0;
    double primaryWaveNumber = 0.0;
    double secondaryWaveNumber = 0.0;
    std::array<glm::dvec3, 3U> primaryWaveDirections{};
    std::array<double, 3U> primaryWavePhases{};
    std::array<glm::dvec3, 3U> secondaryWaveDirections{};
    std::array<double, 3U> secondaryWavePhases{};
};

struct PreparedParentColumnDisaggregationBases {
    std::array<PreparedHorizonDisaggregationBasis, maximumSubgridHorizonsPerCell> horizonBases{};
    std::uint32_t activeHorizonCount = 0U;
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

// Precomputes the column-and-horizon-invariant disaggregation basis once per (parentColumn, horizonUnit).
[[nodiscard]] PreparedHorizonDisaggregationBasis prepareHorizonDisaggregationBasis(
    const simulation::columnStratigraphy::StratigraphicHorizonUnit& parentUnit,
    const glm::dvec3& lagrangianColumnOriginDirection, double parentColumnCharacteristicRadiusMeters,
    double planetRadiusMeters, std::uint32_t horizonIndex, std::uint64_t worldSeed) noexcept;

// Precomputes disaggregation bases for all active horizons of a parent column normalization table.
[[nodiscard]] PreparedParentColumnDisaggregationBases prepareParentColumnDisaggregationBases(
    const ParentColumnNormalizationScaleTable& scaleTable, double planetRadiusMeters, std::uint64_t worldSeed) noexcept;

// Evaluates strictly positive data-driven spatial disaggregation weights using a precomputed basis (0-ULP identical).
[[nodiscard]] DisaggregationSpatialWeights evaluateDisaggregatedHorizonWeightsWithBasis(
    const PreparedHorizonDisaggregationBasis& basis, const glm::dvec3& lagrangianSubcellDirection,
    double localElevationOffsetMeters) noexcept;

// Evaluates strictly positive data-driven spatial disaggregation weights for one subcell and horizon unit using
// Lagrangian material-origin coordinates, transport azimuth, localization fraction, and local relief offset.
[[nodiscard]] DisaggregationSpatialWeights evaluateDisaggregatedHorizonWeights(
    const simulation::columnStratigraphy::StratigraphicHorizonUnit& parentUnit,
    const glm::dvec3& lagrangianSubcellDirection, const glm::dvec3& lagrangianColumnOriginDirection,
    double parentColumnCharacteristicRadiusMeters, double planetRadiusMeters, double localElevationOffsetMeters,
    std::uint32_t horizonIndex, std::uint64_t worldSeed) noexcept;

} // namespace derivean::engine::stratigraphicSubgrid
