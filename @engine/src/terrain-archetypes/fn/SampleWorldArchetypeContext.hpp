#pragma once

#include "crustal-impacts/schema/RegionalImpactCraterSet.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SingleDelaunayTriangleRegion.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "terrain-archetypes/schema/DirectColumnTriangleCache.hpp"
#include "terrain-archetypes/schema/LiveArchetypeEvents.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <array>
#include <cstdint>

namespace derivean::engine::terrainArchetypes {

struct DirectDelaunayLocationResult {
    std::uint32_t nearestCellIndex = 0U;
    std::array<std::uint32_t, 3U> vertexCellIndices{};
    std::array<double, 3U> barycentricWeights{};
    bool valid = false;
};

// Directly locates the SCVT Delaunay triangle via VoronoiSphereGrid walk (with hint), barycentrically interpolates
// raw PlanetarySurfaceRelief / PlanetColumns physical scalars, applies authoritative ImpactCraterCatalog elevation
// deltas, raw SCVT hydrosphere (equipotential water depth, JONSWAP wave fields, Archimedes sea-ice freeboard), and
// clean DayTime live deltas (liveBolideCraters, liveSeismicEdits, localFlow SWE water/magma).
// Invokes zero legacy v5 procedural relief or optics generators.
[[nodiscard]] WorldArchetypeContext sampleWorldArchetypeContextDirect(
    const surfaceExplorer::SurfaceRelief& relief, const core::Vector3Double& surfaceDirectionUnit,
    double planetRadiusMeters, std::uint32_t& delaunayTriangleHintInOut, const LiveArchetypeEvents& liveEvents = {},
    DirectColumnTriangleCache* triangleCache = nullptr) noexcept;

// Direct raw SCVT sampler accepting a pre-extracted PlanetarySurfaceRelief plus optional cached single-triangle
// region, hoisted regional impact crater set, optional live DayTime SurfaceRelief overlays, and optional per-triangle
// corner cache.
[[nodiscard]] WorldArchetypeContext sampleWorldArchetypeContextFromPlanetaryReliefDirect(
    const surfaceExplorer::PlanetarySurfaceRelief& planetary, const core::Vector3Double& surfaceDirectionUnit,
    double planetRadiusMeters, std::uint32_t& delaunayTriangleHintInOut,
    const surfaceExplorer::SingleDelaunayTriangleRegion* singleTriangleRegion = nullptr,
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters = nullptr,
    const surfaceExplorer::SurfaceRelief* liveRelief = nullptr, const LiveArchetypeEvents& liveEvents = {},
    DirectColumnTriangleCache* triangleCache = nullptr, DirectDelaunayLocationResult* locatedOut = nullptr) noexcept;

} // namespace derivean::engine::terrainArchetypes
