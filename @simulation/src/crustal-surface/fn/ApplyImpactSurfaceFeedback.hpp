#pragma once

#include "crustal-impacts/schema/PhysicalBolideImpactEvent.hpp"
#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <span>

namespace derivean::simulation::crustalSurface {

// Conservatively applies physical bolide impact feedback to CrustalSurfaceState:
// 1. Overturns excavated crustal stratigraphy from baked basin bowls onto rim/ejecta aprons (conserving every species
//    volume to < 1e-12) and subtracts realized Airy relief from cellBakedImpactReliefMeters (zero double counting).
// 2. Accretes bolide projectile species volume into surfaceCap on BOTH solid crust and molten magma oceans.
// 3. Writes shock breccia and O'Neill et al. (2017) radial/annular cookie-crack fractures directly into plasticDamage.
// 4. Emplaces Pierazzo-Melosh (2000) impact melt sheets and deposits shock heating flux into surfaceFluidHeatFlux.
void applyImpactSurfaceFeedback(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                const SpeciesPropertyLookup& lookup,
                                std::span<const double> upperMantleDensityKilogramsPerCubicMeter,
                                const crustalImpacts::CrustalImpactSurfaceFeedback& feedback,
                                CrustalSurfaceState& stateInOut);

} // namespace derivean::simulation::crustalSurface
