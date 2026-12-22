#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/MaterialCoordinateMapping.hpp"
#include "crustal-impacts/schema/GardenedRegolithEvaluation.hpp"
#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "crustal-impacts/schema/ImpactCraterSpatialIndex.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <array>
#include <cstdint>

namespace derivean::simulation::crustalImpacts {
namespace detail {

// Evaluates surviving impact-gardened regolith fluence for a single Voronoi vertex across monotonic
// CellImpactHistoryTrack knots using a specified burial attenuation depth scale.
[[nodiscard]] double computeVertexGardenedRegolithStrengthForBurialScale(const ImpactCraterCatalog& catalog,
                                                                         std::uint32_t cellIndex,
                                                                         double burialAttenuationDepthMeters) noexcept;

// Computes bounded [0, 1] gardened-regolith strength at a single Voronoi vertex BEFORE barycentric interpolation.
[[nodiscard]] double computeVertexGardenedRegolithStrength(const ImpactCraterCatalog& catalog,
                                                           std::uint32_t cellIndex) noexcept;

// Computes the fraction of surviving gardened regolith formed strictly AFTER a surface flood of floodBurialDepthMeters.
[[nodiscard]] double computeVertexPostFloodGardenedRegolithStrength(const ImpactCraterCatalog& catalog,
                                                                    std::uint32_t cellIndex,
                                                                    double floodBurialDepthMeters) noexcept;

} // namespace detail

using detail::computeVertexGardenedRegolithStrength;

// Evaluates fluence-gated, material-bound, strictly zero-mean impact-gardened regolith in one single pass, returning
// BOTH the full unflooded regolith AND the chronologically post-flood cohort (sitting atop solidified flood basins).
void evaluateChronologicalImpactGardenedRegolithAtDirection(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const ImpactCraterSpatialIndex& spatialIndex, const core::Vector3Double& unitDirection,
    std::uint32_t nearestCellIndex, double floodBurialDepthMeters, GardenedRegolithEvaluation& totalEvaluationOut,
    GardenedRegolithEvaluation& postFloodEvaluationOut,
    const std::array<std::uint32_t, 3U>* preLocatedVertices = nullptr,
    const std::array<double, 3U>* preLocatedWeights = nullptr, bool elevationOnly = false) noexcept;

// Evaluates fluence-gated, material-bound, strictly zero-mean impact-gardened regolith roughness and sub-40 m
// micro-craters / field boulders. Moves rigidly with drifting plates and returns exact zero when local fluence == 0.
[[nodiscard]] GardenedRegolithEvaluation evaluateImpactGardenedRegolithAtDirection(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const ImpactCraterSpatialIndex& spatialIndex, const core::Vector3Double& unitDirection,
    std::uint32_t nearestCellIndex, const std::array<std::uint32_t, 3U>* preLocatedVertices = nullptr,
    const std::array<double, 3U>* preLocatedWeights = nullptr, bool elevationOnly = false) noexcept;

} // namespace derivean::simulation::crustalImpacts
