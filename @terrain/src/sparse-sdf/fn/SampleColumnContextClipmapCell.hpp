#pragma once

#include "column-stratigraphy/schema/ColumnStratigraphyState.hpp"
#include "sparse-sdf/schema/BaselineColumnFluidState.hpp"
#include "sparse-sdf/schema/CachedVoronoiColumnStratigraphyHot.hpp"
#include "sparse-sdf/schema/GpuColumnContextCell.hpp"
#include "sparse-sdf/schema/SubcellSamplingContext.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "terrain-archetypes/schema/DirectColumnTriangleCache.hpp"
#include "terrain-archetypes/schema/GeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/SharedColumnHorizonProfile.hpp"

#include <cstdint>
#include <span>

namespace derivean::terrain::sparseSdf {

struct EvaluatedColumnContextSample {
    GpuColumnContextCell cell{};
    engine::terrainArchetypes::GeologicalStackRecipe recipe{};
    engine::terrainArchetypes::SharedColumnHorizonProfile horizons{};
    float upwardMarginMeters = 2.0f;
    float downwardMarginMeters = 2.0f;
    std::int32_t cachedStratigraphyColumnIndex = -1;
    bool skipRecipeAndStratigraphy = false;
    bool hasActiveRecipe = false;
    bool isPureSubmergedOcean = false;
};

[[nodiscard]] EvaluatedColumnContextSample sampleColumnContextClipmapCell(
    double eastMeters, double southMeters, float cellSpacingMeters,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief& relief,
    double planetRadiusMeters, bool hasValidPlanetary,
    const simulation::columnStratigraphy::ColumnStratigraphyState* stratigraphyState, std::uint32_t& triangleHintInOut,
    engine::terrainArchetypes::DirectColumnTriangleCache& triangleCache,
    std::span<const CachedVoronoiColumnStratigraphyHot> cachedStratigraphyByColumn = {},
    bool skipBandARecipeAndStratigraphy = false, BaselineColumnFluidState* baselineFluidOut = nullptr,
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot* activeLocalFlowOverlay = nullptr,
    float effectiveElevationSpacingMeters = 0.0f, SubcellSamplingContext* subcellContextOut = nullptr) noexcept;

// Applies the active LocalSurfaceFlowSnapshot (or restores exact pre-localFlow baseline on detach) in-place onto a
// resident GpuColumnContextCell with zero Delaunay walks, zero archetype evaluations, and zero recipe hashing.
// Returns true if the cell's solid bedrock elevation or clipmap surface elevation changed measurably.
[[nodiscard]] bool updateColumnContextCellFluidOnly(
    GpuColumnContextCell& cellInOut, const BaselineColumnFluidState& baseline, double eastMeters, double southMeters,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double planetRadiusMeters,
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot* localFlow) noexcept;

} // namespace derivean::terrain::sparseSdf
