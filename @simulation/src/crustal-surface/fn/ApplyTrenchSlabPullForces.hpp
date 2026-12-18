#pragma once

#include "crustal-surface/fn/BuildThinShellPlateOperator.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <span>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::crustalSurface {

// Computes the physical lithospheric flexural length scale L_flex = (4 * D_flex / (rho_m * g))^(1/4) [m]
// from elastic flexural rigidity D_flex = E * H_e^3 / (12 * (1 - nu^2)) and mantle restoring buoyancy rho_m * g
// (Turcotte & Schubert 2014, §3.16), independent of Voronoi mesh spacing dx (~100 km for mature oceanic plates).
[[nodiscard]] double computeLithosphericFlexuralLengthMeters(double lithosphereThicknessMeters,
                                                             double mantleDensityKilogramsPerCubicMeter,
                                                             double gravityMetersPerSecondSquared) noexcept;

// Applies one-sided trench-localized oceanic slab pull forces distributed strictly across the subducting plate via a
// mesh-independent area-weighted implicit spherical Helmholtz flexural solve (M + L_flex^2 K) u = F_raw (homogeneous
// Neumann barrier on landward overriding-plate cells) with exact 3x3 global zero-net-torque subtraction (Forsyth &
// Uyeda 1975; Conrad & Lithgow-Bertelloni 2002; Schellart 2004; Turcotte & Schubert 2014). Bitwise 1T == NT.
void addOneSidedTrenchSlabPullForces(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                     double planetRadiusMeters, const ThinShellCellInputs& inputs,
                                     double slabPullCouplingFactor, std::span<double> rightHandSideNewtonsInOut,
                                     core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::crustalSurface
