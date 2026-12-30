#pragma once

#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "sparse-sdf/schema/SparseSdfGpuSchemas.hpp"
#include "terrain-archetypes/schema/GeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/SharedColumnHorizonProfile.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::render::sparseSdf {

inline constexpr std::uint32_t sparseSdfInternHashTableCapacity = 2048U;
inline constexpr std::uint32_t sparseSdfInternHashTableMask = sparseSdfInternHashTableCapacity - 1U;
inline constexpr std::uint32_t sparseSdfInternInvalidSlotIndex = 0xFFFFFFFFU;
inline constexpr std::uint32_t sparseSdfLocalFlowBaselineRingCount = 3U;
inline constexpr std::uint32_t sparseSdfLocalFlowBaselineCellCount =
    sparseSdfLocalFlowBaselineRingCount * sparseSdfClipmapCellsPerRing;

struct ClipmapDirtyChartRectangle {
    double minimumChartX = 0.0;
    double maximumChartX = 0.0;
    double minimumChartZ = 0.0;
    double maximumChartZ = 0.0;
    bool valid = false;
};

struct DirtyClipmapBufferSpan {
    std::uint32_t firstCellIndex = 0U;
    std::uint32_t cellCount = 0U;
};

struct DirtyClipmapCoordinate {
    std::int32_t cellX = 0;
    std::int32_t cellZ = 0;
    std::uint32_t storageIndex = 0U;
    bool fluidOnlyPatch = false;
};

struct CachedVoronoiColumnStratigraphy {
    engine::terrainArchetypes::SharedColumnHorizonProfile horizons{};
    GpuColumnStratigraphyRecord packedRecord{};
    std::uint64_t packedHash = 0U;
    bool valid = false;
};

struct OpenAddressedInternSlot {
    std::uint64_t hash = 0U;
    std::uint32_t entryIndex = sparseSdfInternInvalidSlotIndex;
};

// Pre-localFlow baseline fluid and thermal state cached for Rings 0..2 so SWE wave ticks and localFlow attach/detach
// transitions patch fluid fields in-place with zero Delaunay walks, archetype evaluations, or recipe hashing.
struct BaselineColumnFluidState {
    float solidBedElevationMeters = 0.0f;
    float baseMacroElevationMeters = 0.0f;
    float fluidSurfaceElevationMeters = 0.0f;
    float waterDepthMeters = 0.0f;
    float surfaceTemperatureKelvin = 288.15f;
    float fluidTemperatureKelvin = 288.15f;
    float oceanSignificantWaveHeightMeters = 0.0f;
    float oceanPeakWavePeriodSeconds = 0.0f;
    float fluidDirectionEast = 1.0f;
    float fluidDirectionSouth = 0.0f;
    float fluidFlowVelocityMetersPerSecond = 0.0f;
    float surfaceIceFraction = 0.0f;
    float seaIceFreeboardDeltaMeters = 0.0f;
    float surfaceLiquidFraction = 0.0f;
    float crustalTotalThicknessMeters = 0.0f;
    float liveWaveExposureFraction = 1.0f;
    float liveBreakingFoamFraction = 0.0f;
    float fluidWetness = 0.0f;
    std::uint32_t packedFluidChannels = 0U;
    std::uint32_t baseColumnFlags = 0U;
    float clipmapSurfaceElevationMeters = 0.0f;
    float clipmapSkinTemperatureKelvin = 288.15f;
    bool hasWater = false;
    bool hasNearbyWaterSurface = false;
    bool isMolten = false;
    bool valid = false;
};

struct EvaluatedClipmapCellScratch {
    GpuColumnContextCell cell{};
    GpuGeologicalStackRecipe packedRecipe{};
    std::uint64_t recipeHash = 0U;
    float upwardMarginMeters = 2.0f;
    float downwardMarginMeters = 2.0f;
    std::int32_t cachedStratigraphyColumnIndex = -1;
    std::int32_t fallbackStratigraphyIndex = -1;
    bool skipRecipeAndStratigraphy = false;
};

struct ToroidalClipmapRingState {
    std::uint32_t gridSide = 0U;
    std::uint32_t bufferBaseCellOffset = 0U;
    float cellSpacingMeters = 1.0f;
    std::int32_t originCellX = 0;
    std::int32_t originCellZ = 0;
    float preservedOriginEastMeters = 0.0f;
    float preservedOriginSouthMeters = 0.0f;
    bool hasPreservedOriginChartMeters = false;
    bool initialized = false;
};

// Pure data state for the unified 7-ring toroidal 2D ColumnContextClipmap (0.5 m .. 1,048 km, 19.25 MiB VRAM),
// deduplicated stack recipe & 16-horizon stratigraphy tables, live Day-Time modification deltas, per-ring active fluid
// & emission counters, Band A overhang margins, and persistent scratch/cache buffers (zero per-frame heap churn).
struct ColumnContextClipmapState {
    std::array<ToroidalClipmapRingState, sparseSdfClipmapRingCount> rings{};
    std::array<std::uint32_t, sparseSdfClipmapRingCount> ringTranslucentFluidCellCounts{};
    std::array<std::uint32_t, sparseSdfClipmapRingCount> ringOpaqueFluidCellCounts{};
    std::array<std::uint32_t, sparseSdfClipmapRingCount> ringHighEmissionCellCounts{};
    std::vector<GpuColumnContextCell> cpuCells;
    std::vector<float> cpuUpwardMarginsMeters;
    std::vector<float> cpuDownwardMarginsMeters;
    std::vector<BaselineColumnFluidState> baselineFluidCells;
    std::vector<GpuGeologicalStackRecipe> gpuRecipes;
    std::array<OpenAddressedInternSlot, sparseSdfInternHashTableCapacity> recipeInternTable{};
    std::vector<GpuColumnStratigraphyRecord> gpuStratigraphyRecords;
    std::array<OpenAddressedInternSlot, sparseSdfInternHashTableCapacity> stratigraphyInternTable{};
    std::vector<GpuLiveModificationDelta> liveModificationDeltas;
    std::uint32_t activeTableEpoch = 0U;
    std::uint32_t recipeEpochWriteCursor = 1U;
    std::uint32_t stratigraphyEpochWriteCursor = 1U;

    // Persistent Voronoi column stratigraphy cache preserved across same-planet chart re-anchors.
    std::vector<CachedVoronoiColumnStratigraphy> cachedVoronoiStratigraphy;
    std::vector<std::uint32_t> cachedColumnInternedStratigraphyIndex;
    std::uint64_t cachedStratigraphyPlanetSeed = 0U;
    std::uint64_t cachedStratigraphyBaseRevision = 0U;
    const void* cachedStratigraphyStatePointer = nullptr;

    // Persistent per-ring evaluation scratch buffers eliminating ~206 MB transient heap churn per chart re-anchor.
    std::vector<DirtyClipmapCoordinate> scratchDirtyCoordinates;
    std::vector<EvaluatedClipmapCellScratch> scratchEvaluatedSamples;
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

} // namespace derivean::render::sparseSdf
