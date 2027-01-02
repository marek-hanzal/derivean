#pragma once

#include "brittle-discontinuity/schema/TileStructuralShellCache.hpp"
#include "stratified-continuum/schema/StratifiedCompilationColumnInput.hpp"
#include "stratified-continuum/schema/StratifiedContinuumMaterialCatalog.hpp"
#include "stratigraphic-subgrid/fn/DisaggregateColumnStratigraphyWeights.hpp"
#include "stratigraphic-subgrid/schema/ParentColumnNormalizationScaleTable.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <span>
#include <vector>

namespace derivean::engine::surfaceExplorer {

// Tile-scoped read-only acceleration cache hoisting parent Voronoi column disaggregation bases and 3x3x3
// brittle-discontinuity shell caches for 0-ULP bitwise-identical multi-horizon column sampling across a tile.
struct StratifiedTileAuthoritativeSamplingContext {
    struct CachedParentColumnEntry {
        std::uint32_t cellIndex = 0U;
        // Borrows pointer-stable table from PlanetarySurfaceRelief::processFields.regionalLandscapeCache during tile
        // compile.
        const stratigraphicSubgrid::ParentColumnNormalizationScaleTable* table = nullptr;
        stratigraphicSubgrid::PreparedParentColumnDisaggregationBases preparedBases{};
    };

    bool hasAuthoritativeStratigraphy = false;
    double planetRadiusMeters = 6'371'000.0;
    std::vector<CachedParentColumnEntry> parentColumns{};
    brittleDiscontinuity::TileStructuralShellCache macroShearShellCache{};
    brittleDiscontinuity::TileStructuralShellCache mesoShearShellCache{};
    brittleDiscontinuity::TileStructuralShellCache intrusionShellCache{};
};

// Precomputes tile-scoped parent-column disaggregation bases and structural shell caches for all anchor directions
// covering a StratifiedMatterVolumeTile (0-ULP identical to standalone per-column sampling).
[[nodiscard]] StratifiedTileAuthoritativeSamplingContext prepareStratifiedTileAuthoritativeSamplingContext(
    const PlanetarySurfaceRelief& planetary, std::span<const glm::dvec3> sampleDirectionsUnit,
    double planetRadiusMeters);

// Populates the authoritative multi-horizon stratigraphic stack and 3D structural deformation onto columnInputInOut
// at unitDirection using a precomputed tile context (or directly when context is nullptr).
void populateAuthoritativeColumnHorizonStack(
    const PlanetarySurfaceRelief& planetary, const StratifiedTileAuthoritativeSamplingContext* context,
    const glm::dvec3& unitDirection, double sampledElevationMeters, double planetRadiusMeters,
    const stratifiedContinuum::StratifiedContinuumMaterialCatalog& catalog, std::uint32_t& triangleHintInOut,
    stratifiedContinuum::StratifiedCompilationColumnInput& columnInputInOut) noexcept;

// Extracts physics-only stratified column boundary conditions and the full disaggregated 16-horizon stratigraphic
// stack from authoritative planetary stratigraphy and 16 m mesoscale relief for compiling a StratifiedMatterVolumeTile
// without leaking named geological entities into @engine/src/stratified-continuum.
[[nodiscard]] stratifiedContinuum::StratifiedCompilationColumnInput sampleStratifiedContinuumColumnInput(
    const PlanetarySurfaceRelief& planetary, const glm::dvec3& unitDirection, double filterWidthMeters,
    std::uint32_t& triangleHintInOut, bool includeAuthoritativeHorizonStack = true) noexcept;

} // namespace derivean::engine::surfaceExplorer
