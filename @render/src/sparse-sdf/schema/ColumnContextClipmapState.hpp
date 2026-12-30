#pragma once

#include "sparse-sdf/schema/SparseSdfGpuSchemas.hpp"
#include "terrain-archetypes/schema/GeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/SharedColumnHorizonProfile.hpp"

#include <cstdint>
#include <vector>

namespace derivean::render::sparseSdf {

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

// Pure data state for the CPU->GPU Band A 2-ring toroidal 2D ColumnContextClipmap (Ring 0: 128x128 @ 0.5 m, Ring 1:
// 128x128 @ 3.0 m, 4.00 MB VRAM), deduplicated stack recipe & 16-horizon stratigraphy tables, live Day-Time
// modification deltas, and per-cell upward/downward overhang margin envelopes for coarse pre-pass brick culling.
struct ColumnContextClipmapState {
    ToroidalClipmapRingState ring0{};
    ToroidalClipmapRingState ring1{};
    std::vector<GpuColumnContextCell> cpuCells;
    std::vector<float> cpuUpwardMarginsMeters;
    std::vector<float> cpuDownwardMarginsMeters;
    std::vector<engine::terrainArchetypes::GeologicalStackRecipe> cpuRecipes;
    std::vector<GpuGeologicalStackRecipe> gpuRecipes;
    std::vector<engine::terrainArchetypes::SharedColumnHorizonProfile> cpuStratigraphyProfiles;
    std::vector<GpuColumnStratigraphyRecord> gpuStratigraphyRecords;
    std::vector<GpuLiveModificationDelta> liveModificationDeltas;
    std::uint32_t lastDirtyCellCount = 0U;
    bool initialized = false;
};

} // namespace derivean::render::sparseSdf
