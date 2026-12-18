#pragma once

#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "crustal-impacts/schema/ImpactCraterRecord.hpp"
#include "crustal-impacts/schema/ImpactFootprintScratch.hpp"
#include "crustal-impacts/schema/PhysicalBolideImpactEvent.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

namespace derivean::simulation::crustalImpacts {

// Permanently bakes one crater (resolved basin OR evicted macro crater) onto the L_surface Voronoi mesh using exact
// Voronoi-polygon fan-triangle quadrature with machine-precision (< 1e-14) signed volume conservation.
// Updates catalogInOut.cellBakedImpactReliefMeters and optionally emits stratigraphic overturning + damage feedback.
void bakeImpactCraterIntoSurfaceGrid(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                     double planetRadiusMeters, const ImpactCraterRecord& crater,
                                     ImpactCraterCatalog& catalogInOut,
                                     CrustalImpactSurfaceFeedback* surfaceFeedbackOut = nullptr,
                                     ImpactFootprintScratch* scratch = nullptr);

} // namespace derivean::simulation::crustalImpacts
