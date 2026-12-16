#pragma once

#include "crustal-surface/fn/BuildThinShellPlateOperator.hpp"
#include "crustal-surface/fn/SolveViscoPlasticPlateMotion.hpp"
#include "crustal-surface/schema/CrustalSurfaceConfiguration.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <span>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::crustalSurface {

// Updates persistent lithospheric plastic damage (Bercovici & Ricard 2014 production + Arrhenius healing),
// writes solved tangent velocities and strain rates onto CrustalSurfaceState, and computes plateness metrics.
void updatePlateDamageAndMetrics(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                 const ThinShellCellInputs& inputs, const ThinShellAssembledSystem& system,
                                 std::span<const double> velocityEastNorthInterleaved, double durationSeconds,
                                 const CrustalSurfaceConfiguration& configuration, CrustalSurfaceState& stateInOut,
                                 PlateMotionSolveSummary& summaryInOut, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::crustalSurface
