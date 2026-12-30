#pragma once

#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "sparse-sdf/schema/SparseSdfGpuSchemas.hpp"
#include "terrain-archetypes/schema/GeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/SharedColumnHorizonProfile.hpp"

#include <array>
#include <cstdint>
#include <unordered_map>
#include <vector>

namespace derivean::render::sparseSdf {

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

struct ToroidalClipmapRingState {
    std::uint32_t gridSide = 0U;
    std::uint32_t bufferBaseCellOffset = 0U;
    float cellSpacingMeters = 1.0f;
    std::int32_t originCellX = 0;
    std::int32_t originCellZ = 0;
    bool initialized = false;
};

// Pure data state for the unified 7-ring toroidal 2D ColumnContextClipmap (0.5 m .. 1,048 km, 19.25 MiB VRAM),
// deduplicated stack recipe & 16-horizon stratigraphy tables, live Day-Time modification deltas, per-ring active fluid
// & emission counters, and Band A upward/downward overhang margins for coarse pre-pass brick culling.
struct ColumnContextClipmapState {
    std::array<ToroidalClipmapRingState, sparseSdfClipmapRingCount> rings{};
    std::array<std::uint32_t, sparseSdfClipmapRingCount> ringTranslucentFluidCellCounts{};
    std::array<std::uint32_t, sparseSdfClipmapRingCount> ringOpaqueFluidCellCounts{};
    std::array<std::uint32_t, sparseSdfClipmapRingCount> ringHighEmissionCellCounts{};
    std::vector<GpuColumnContextCell> cpuCells;
    std::vector<float> cpuUpwardMarginsMeters;
    std::vector<float> cpuDownwardMarginsMeters;
    std::vector<engine::terrainArchetypes::GeologicalStackRecipe> cpuRecipes;
    std::vector<GpuGeologicalStackRecipe> gpuRecipes;
    std::unordered_map<std::uint64_t, std::uint32_t> recipeHashToIndex;
    std::vector<engine::terrainArchetypes::SharedColumnHorizonProfile> cpuStratigraphyProfiles;
    std::vector<GpuColumnStratigraphyRecord> gpuStratigraphyRecords;
    std::unordered_map<std::uint64_t, std::uint32_t> stratigraphyHashToIndex;
    std::vector<GpuLiveModificationDelta> liveModificationDeltas;
    ClipmapDirtyChartRectangle previousLocalFlowBounds{};
    std::uint32_t lastDirtyCellCount = 0U;
    std::uint32_t lastDirtyRingMask = 0U;
    bool hasAnyTranslucentFluidCells = false;
    bool hasAnyOpaqueFluidCells = false;
    bool hasAnyHighEmissionCells = false;
    bool initialized = false;
};

} // namespace derivean::render::sparseSdf
