#pragma once

#include "column-impacts/fn/EvolveColumnImpacts.hpp"
#include "column-impacts/schema/CachedCellIncidentTriangles.hpp"
#include "crustal-impacts/schema/ImpactCraterRecord.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <expected>
#include <memory>
#include <span>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnImpacts {
namespace detail {

[[nodiscard]] std::shared_ptr<const CachedCellIncidentTriangles> acquireCellIncidentTriangles(
    const world::voronoiSphere::VoronoiSphereGrid& grid);

} // namespace detail

// O(1) basis-factorized positive rim + continuous ejecta volume matching computeCraterPositiveRimVolumeCubicMeters
// within < 1% across unburied and interior-flooded (Stage 1) craters, falling back directly to exact Gauss-Legendre
// quadrature whenever Stage 2 burial submerges any portion of the raised rim above the pre-impact datum.
[[nodiscard]] double computeEvictedCraterPositiveRimVolumeCubicMeters(const crustalImpacts::ImpactCraterRecord& record,
                                                                      double gravityMetersPerSecondSquared) noexcept;

[[nodiscard]] double computeResidualMacroCraterReliefMeters(const crustalImpacts::ImpactCraterRecord& record) noexcept;

[[nodiscard]] std::expected<void, std::string> evolveSurvivingSubResolutionMacroCraters(
    planetColumns::PlanetColumns& columns, double beginSeconds, double endSeconds, double durationSeconds,
    double planetRadiusMeters, double gravityMetersPerSecondSquared,
    std::span<const core::Vector3Double> cellPlateVelocityVectors, bool hasAnyPlateMotion,
    const ColumnImpactSurfaceResurfacing& surfaceResurfacing, const NewlyCreatedMacroCraters* newlyCreated,
    core::WorkQueue* workQueue);

} // namespace derivean::simulation::columnImpacts
