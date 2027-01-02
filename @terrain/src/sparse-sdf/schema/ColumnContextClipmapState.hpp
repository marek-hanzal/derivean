#pragma once

#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "sparse-sdf/schema/BaselineColumnFluidState.hpp"
#include "sparse-sdf/schema/CachedVoronoiColumnStratigraphyCold.hpp"
#include "sparse-sdf/schema/CachedVoronoiColumnStratigraphyHot.hpp"
#include "sparse-sdf/schema/ClipmapDirtyChartRectangle.hpp"
#include "sparse-sdf/schema/ColumnContextSpatialEnvelopeTile.hpp"
#include "sparse-sdf/schema/DirtyClipmapBufferSpan.hpp"
#include "sparse-sdf/schema/DirtyClipmapCoordinate.hpp"
#include "sparse-sdf/schema/EvaluatedClipmapCellHotScratch.hpp"
#include "sparse-sdf/schema/GpuColumnContextCell.hpp"
#include "sparse-sdf/schema/GpuColumnStratigraphyRecord.hpp"
#include "sparse-sdf/schema/GpuGeologicalStackRecipe.hpp"
#include "sparse-sdf/schema/OpenAddressedInternSlot.hpp"
#include "sparse-sdf/schema/SubcellRawElevationTriple.hpp"
#include "sparse-sdf/schema/ToroidalClipmapRingState.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::terrain::sparseSdf {

// Pure data state for the unified 9-ring toroidal 2D ColumnContextClipmap (0.5 m .. 1,048 km, 24.75 MiB VRAM),
// deduplicated stack recipe & 16-horizon stratigraphy tables, per-ring active fluid & emission counters, Band A
// overhang margins, and persistent scratch/cache buffers (zero per-frame heap churn).
struct ColumnContextClipmapState {
    std::array<ToroidalClipmapRingState, sparseSdfClipmapRingCount> rings{};
    std::array<std::uint32_t, sparseSdfClipmapRingCount> ringTranslucentFluidCellCounts{};
    std::array<std::uint32_t, sparseSdfClipmapRingCount> ringOpaqueFluidCellCounts{};
    std::array<std::uint32_t, sparseSdfClipmapRingCount> ringHighEmissionCellCounts{};
    std::array<std::uint32_t, sparseSdfClipmapRingCount> ringMatterClassMasks{};
    std::uint32_t activeMatterClassMask = 0U;
    std::vector<GpuColumnContextCell> cpuCells;
    std::vector<SubcellRawElevationTriple> ringSubcellRawElevations;
    std::vector<ColumnContextSpatialEnvelopeTile> mortonEnvelopeTiles;
    std::vector<BaselineColumnFluidState> baselineFluidCells;
    std::vector<GpuGeologicalStackRecipe> gpuRecipes;
    std::array<OpenAddressedInternSlot, sparseSdfInternHashTableCapacity> recipeInternTable{};
    std::vector<GpuColumnStratigraphyRecord> gpuStratigraphyRecords;
    std::array<OpenAddressedInternSlot, sparseSdfInternHashTableCapacity> stratigraphyInternTable{};
    std::uint32_t activeTableEpoch = 0U;
    std::uint32_t recipeEpochWriteCursor = 1U;
    std::uint32_t stratigraphyEpochWriteCursor = 1U;
    std::uint64_t internTableOverflowCount = 0U;
    bool loggedInternTableOverflow = false;

    // Persistent Voronoi column stratigraphy cache preserved across same-planet chart re-anchors, split into hot
    // horizon profiles (parallel cell sampling) and cold 544 B packed GPU records (once-per-column epoch interning).
    std::vector<CachedVoronoiColumnStratigraphyHot> cachedVoronoiStratigraphyHot;
    std::vector<CachedVoronoiColumnStratigraphyCold> cachedVoronoiStratigraphyCold;
    std::vector<std::uint32_t> cachedColumnInternedStratigraphyIndex;
    std::uint64_t cachedStratigraphyPlanetSeed = 0U;
    std::uint64_t cachedStratigraphyBaseRevision = 0U;
    const void* cachedStratigraphyStatePointer = nullptr;
    const void* cachedStratigraphyPlanetaryCellsPointer = nullptr;

    // Persistent per-ring evaluation scratch buffers eliminating ~206 MB transient heap churn per chart re-anchor,
    // with cold 240 B packed recipes split out-of-line so ocean & horizon cells never pollute hot commit scans.
    std::vector<DirtyClipmapCoordinate> scratchDirtyCoordinates;
    std::vector<EvaluatedClipmapCellHotScratch> scratchEvaluatedSamples;
    std::vector<GpuGeologicalStackRecipe> scratchPackedRecipes;
    std::vector<GpuColumnStratigraphyRecord> scratchFallbackStratigraphyRecords;
    std::vector<std::uint64_t> scratchFallbackStratigraphyHashes;
    std::array<std::array<std::uint64_t, 2U>, sparseSdfClipmapRingSide> scratchDirtyRowColumnMasks{};
    std::array<std::array<std::uint64_t, 2U>, sparseSdfClipmapRingSide> scratchSlopeRowColumnMasks{};

    ClipmapDirtyChartRectangle previousLocalFlowBounds{};
    std::uint32_t pendingFullRebuildRingMask = 0U;
    std::uint32_t minimumValidRingIndex = 0U;
    std::uint32_t maximumValidRingCount = sparseSdfClipmapRingCount;
    std::uint32_t lastDirtyCellCount = 0U;
    std::uint32_t lastDirtyRingMask = 0U;
    std::uint32_t lastScrolledRingMask = 0U;
    std::uint32_t lastMutatedSolidRingMask = 0U;
    std::uint32_t lastDirtyFluidRingMask = 0U;
    bool hasAnyTranslucentFluidCells = false;
    bool hasAnyOpaqueFluidCells = false;
    bool hasAnyHighEmissionCells = false;
    bool initialized = false;
};

} // namespace derivean::terrain::sparseSdf
