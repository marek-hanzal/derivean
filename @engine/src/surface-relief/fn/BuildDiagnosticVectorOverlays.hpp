#pragma once

#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "crustal-tectonics/schema/TectonicSurfaceState.hpp"
#include "spherical-multigrid/schema/SphericalGridHierarchy.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <glm/vec4.hpp>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::surfaceExplorer {

// Packs world-space tangent plate velocity arrows (xyz = unit tangent strictly orthogonal to cell normal,
// w = normalized arrow strength in [0, 1]) from authoritative CrustalSurfaceState plate velocities.
// Returns an empty vector when authoritative velocity arrays are absent (zero fabrication).
[[nodiscard]] std::vector<glm::vec4> buildPlateVelocityVectorOverlay(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
    const simulation::crustalSurface::CrustalSurfaceState* crustalSurface, core::WorkQueue* workQueue = nullptr);

// Packs world-space tangent trench slab-pull force arrows from authoritative subducted slab negative buoyancy
// and local (east, north) pull directions. Returns an empty vector when slab-pull fields are absent.
[[nodiscard]] std::vector<glm::vec4> buildSlabPullVectorOverlay(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
    const simulation::crustalSurface::CrustalSurfaceState* crustalSurface, core::WorkQueue* workQueue = nullptr);

// Packs world-space tangent lithospheric ridge-push force arrows from the spherical surface gradient of
// thermal lithospheric potential +grad(H_th^2) (Turcotte & Schubert 2014 Eq. 6.382; points away from thin
// spreading ridges toward thicker older lithosphere). Returns empty when thermalLithosphereThicknessMeters is absent.
[[nodiscard]] std::vector<glm::vec4> buildRidgePushVectorOverlay(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, double meanSurfaceRadiusMeters,
    const simulation::crustalSurface::CrustalSurfaceState* crustalSurface, core::WorkQueue* workQueue = nullptr);

// Packs world-space tangent upper-mantle convection velocity arrows interpolated pole-safely from authoritative
// TectonicSurfaceState L_mantle velocities onto L_surface via MantleToSurfaceGridMapping. Returns empty when absent.
[[nodiscard]] std::vector<glm::vec4> buildMantleVelocityVectorOverlay(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
    const world::voronoiSphere::VoronoiSphereGrid& mantleGrid,
    const simulation::sphericalMultigrid::MantleToSurfaceGridMapping* mantleMapping,
    const simulation::crustalTectonics::TectonicSurfaceState* tectonicSurface, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::engine::surfaceExplorer
