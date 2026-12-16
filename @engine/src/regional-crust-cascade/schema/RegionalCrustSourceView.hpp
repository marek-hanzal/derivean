#pragma once

#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "crustal-impacts/schema/ImpactCraterSpatialIndex.hpp"
#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "surface-relief/schema/SurfaceStratigraphyColumn.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <span>

namespace derivean::engine::regionalCrustCascade {

// Read-only view of authoritative L_surface crustal fields shared identically by PlanetarySurfaceRelief and
// UnifiedAuthoritativeElevationSampler so every subsystem materializes bitwise-identical Stage A and Stage B tiles.
struct RegionalCrustSourceView {
    const world::voronoiSphere::VoronoiSphereGrid* surfaceGrid = nullptr;
    const simulation::crustalSurface::CrustalSurfaceState* crustalSurface = nullptr;
    const simulation::crustalImpacts::ImpactCraterCatalog* impactCatalog = nullptr;
    const simulation::crustalImpacts::ImpactCraterSpatialIndex* impactSpatialIndex = nullptr;

    // Pre-extracted per-cell buffers (non-empty when invoked via PlanetarySurfaceRelief).
    // When empty, solvers lazily extract the ~10-25 touched Voronoi cells via speciesLookup/opticalLookup.
    std::span<const double> cellElevationsMeters{};
    std::span<const double> cellHorizonElevationsMeters{};
    std::span<const float> cellPlasticDamages{};
    std::span<const float> cellSlopeMagnitudes{};
    std::span<const float> cellSurfaceTemperaturesKelvin{};
    std::span<const surfaceExplorer::CellStratigraphySummary> cellStratigraphy{};

    const simulation::crustalSurface::SpeciesPropertyLookup* speciesLookup = nullptr;
    const surfaceExplorer::SpeciesOpticalLookup* opticalLookup = nullptr;

    double planetRadiusMeters = 0.0;
    double characteristicCellSpacingMeters = 0.0;
    std::uint64_t sourceRunIdentity = 0U;
    std::uint64_t sourceMatterRevision = 0U;
    std::uint64_t sourceCrustalSurfaceRevision = 0U;
    bool hasPlasticDamage = false;
    bool hasStratigraphy = false;
    bool usesCrustalSurfaceGrid = false;
};

} // namespace derivean::engine::regionalCrustCascade
