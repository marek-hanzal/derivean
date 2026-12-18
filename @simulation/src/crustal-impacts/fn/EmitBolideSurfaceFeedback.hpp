#pragma once

#include "crustal-impacts/fn/BolideImpactPhysics.hpp"
#include "crustal-impacts/schema/ImpactFootprintScratch.hpp"
#include "crustal-impacts/schema/PhysicalBolideImpactEvent.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>

namespace derivean::simulation::crustalImpacts {

// Emits physical bolide material accretion (solid crust AND molten magma ocean), shock heating flux, impact melt
// sheet volume, and O'Neill et al. (2017) giant-impact radial/annular cookie-crack plastic damage into surfaceFeedback.
void emitBolidePhysicalSurfaceFeedback(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                       double planetRadiusMeters, double stepDurationSeconds,
                                       std::uint32_t hostCellIndex, const PhysicalBolideImpactEvent& bolide,
                                       const BolideImpactSurfaceResponse& response, double targetYieldStressPascals,
                                       std::uint64_t impactFractureSeed,
                                       CrustalImpactSurfaceFeedback& surfaceFeedbackOut,
                                       ImpactFootprintScratch* scratch = nullptr);

} // namespace derivean::simulation::crustalImpacts
