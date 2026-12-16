#pragma once

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/schema/CrustalSurfaceConfiguration.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "crustal-tectonics/fn/AdvanceVolcanicColumn.hpp"
#include "spherical-multigrid/schema/SphericalGridHierarchy.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <span>

namespace derivean::simulation::crustalSurface {

struct LavaEmplacementSummary {
    double totalRequestedVolumeCubicMeters = 0.0;
    double totalEmplacedVolumeCubicMeters = 0.0;
    double relativeVolumeConservationError = 0.0;
    std::uint32_t wettedCellCount = 0U;
    std::uint32_t fissureEruptionCount = 0U;
};

// Emplaces physically erupted volcanic volumes from 3D mantle columns onto the L_surface 2D crustal tier:
// - Continuous horizontal strain-rate tensor distributes extensional eruptions linearly along tensile fissures
//   and compressive/neutral plume eruptions onto the weakest damaged conduit (zero FaultRegime branching).
// - Viscous Huppert (1982) downhill gravitational spread + Roscoe-Einstein crystal stiffening + radiative
//   solidification naturally forms wide basaltic flood plains/shields vs steep viscous felsic domes with
//   exact volume conservation (< 1e-13) and zero cosmetic size/height clamps.
// - Exsolved volcanic volatiles (e.g. sulfur) condense conservatively onto cool vent aprons in Surface Cap.
[[nodiscard]] LavaEmplacementSummary emplaceViscousVolcanicLava(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
    const sphericalMultigrid::MantleToSurfaceGridMapping& mapping,
    std::span<const crustalTectonics::VolcanicColumnEruptionRecord> eruptions,
    std::span<const double> surfaceGravityMetersPerSecondSquared, double stepDurationSeconds,
    const CrustalSurfaceConfiguration& configuration, CrustalSurfaceState& stateInOut);

} // namespace derivean::simulation::crustalSurface
