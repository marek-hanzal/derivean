#pragma once

#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <span>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::crustalImpacts {

// Advects material-bound per-cell impact state across one Deep-Time step with horizontal plate velocity:
// - RK2 semi-Lagrangian transport of Lagrangian material origins (cellMaterialOriginX/Y/Z), surface remelt
//   generations, and intensive per-cell bombardment/burial/degradation history.
// - Strictly conservative antisymmetric finite-volume upwind advection of permanently baked impact relief
//   (preserving planetary integral to < 1e-13).
void advectImpactCatalogPerCellState(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                     double planetRadiusMeters, double stepDurationSeconds,
                                     std::span<const float> plateVelocityEastMetersPerSecond,
                                     std::span<const float> plateVelocityNorthMetersPerSecond,
                                     ImpactCraterCatalog& catalogInOut, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::crustalImpacts
