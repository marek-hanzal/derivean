#pragma once

#include "crustal-surface/fn/BuildThinShellPlateOperator.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <span>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::crustalSurface {

// Applies one-sided trench-localized oceanic slab pull forces (50% on trench cell + 50% on strictly seaward
// subducting-plate neighbors) with exact global zero net torque subtraction (Forsyth & Uyeda 1975; Conrad & Lithgow-
// Bertelloni 2002; Turcotte & Schubert 2014 Ch. 6). Race-free gather with bitwise 1T == NT determinism.
void addOneSidedTrenchSlabPullForces(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                     double planetRadiusMeters, const ThinShellCellInputs& inputs,
                                     double slabPullCouplingFactor, std::span<double> rightHandSideNewtonsInOut,
                                     core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::crustalSurface
