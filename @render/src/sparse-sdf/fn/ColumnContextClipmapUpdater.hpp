#pragma once

#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "sparse-sdf/schema/SparseSdfGpuSchemas.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "terrain-archetypes/schema/GeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/SharedColumnHorizonProfile.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstdint>
#include <span>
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

// Sole CPU->GPU geological data bridge for Band A GPU Sparse SDF: maintains a 2-ring toroidal 2D ColumnContextClipmap
// (Ring 0: 128x128 @ 0.5 m, Ring 1: 256x256 @ 1.5 m), deduplicated stack recipe & 16-horizon stratigraphy tables,
// live Day-Time modification deltas, and fast CPU height-envelope queries for coarse pre-pass brick culling.
class ColumnContextClipmapUpdater final {
  public:
    ColumnContextClipmapUpdater();

    void reset() noexcept;

    // Evaluates strictly dirty toroidal strips in parallel via core::WorkQueue and populates dirty upload spans.
    void updateForObserver(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                           const engine::surfaceExplorer::SurfaceRelief& relief, double planetRadiusMeters,
                           core::WorkQueue* workQueue, bool forceFullRefresh,
                           std::vector<DirtyClipmapBufferSpan>& dirtySpansOut, bool& tablesChangedOut,
                           bool& liveDeltasChangedOut);

    // Coarse pre-pass surface height & upward/downward overhang margin envelope query over a brick footprint
    // [eastMin..eastMax] x [southMin..southMax] used BEFORE allocating brick pool slots (zero VRAM wasted on air or
    // deep bedrock).
    void queryElevationEnvelopeMeters(float eastMinMeters, float eastMaxMeters, float southMinMeters,
                                      float southMaxMeters, float& minimumElevationMetersOut,
                                      float& maximumElevationMetersOut, float& upwardMarginMetersOut,
                                      float& downwardMarginMetersOut) const noexcept;

    [[nodiscard]] float sampleCenterSurfaceElevationMeters(float chartEastMeters,
                                                           float chartSouthMeters) const noexcept;

    [[nodiscard]] const ToroidalClipmapRingState& ring0() const noexcept {
        return ring0_;
    }

    [[nodiscard]] const ToroidalClipmapRingState& ring1() const noexcept {
        return ring1_;
    }

    [[nodiscard]] std::span<const GpuColumnContextCell> cpuCells() const noexcept {
        return cpuCells_;
    }

    [[nodiscard]] std::span<const GpuGeologicalStackRecipe> stackRecipes() const noexcept {
        return gpuRecipes_;
    }

    [[nodiscard]] std::span<const GpuColumnStratigraphyRecord> stratigraphyRecords() const noexcept {
        return gpuStratigraphyRecords_;
    }

    [[nodiscard]] std::span<const GpuLiveModificationDelta> liveModificationDeltas() const noexcept {
        return liveModificationDeltas_;
    }

    [[nodiscard]] std::uint32_t lastDirtyCellCount() const noexcept {
        return lastDirtyCellCount_;
    }

  private:
    void evaluateRingDirtyCells(ToroidalClipmapRingState& ring, std::int32_t targetOriginX, std::int32_t targetOriginZ,
                                bool fullRebuild, const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                const engine::surfaceExplorer::SurfaceRelief& relief, double planetRadiusMeters,
                                core::WorkQueue* workQueue, std::vector<DirtyClipmapBufferSpan>& dirtySpansOut,
                                bool& tablesChangedOut);

    void rebuildLiveModificationDeltas(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                       const engine::surfaceExplorer::SurfaceRelief& relief, double planetRadiusMeters,
                                       bool& liveDeltasChangedOut);

    ToroidalClipmapRingState ring0_{};
    ToroidalClipmapRingState ring1_{};
    std::vector<GpuColumnContextCell> cpuCells_;
    std::vector<float> cpuUpwardMarginsMeters_;
    std::vector<float> cpuDownwardMarginsMeters_;
    std::vector<engine::terrainArchetypes::GeologicalStackRecipe> cpuRecipes_;
    std::vector<GpuGeologicalStackRecipe> gpuRecipes_;
    std::vector<engine::terrainArchetypes::SharedColumnHorizonProfile> cpuStratigraphyProfiles_;
    std::vector<GpuColumnStratigraphyRecord> gpuStratigraphyRecords_;
    std::vector<GpuLiveModificationDelta> liveModificationDeltas_;
    std::uint32_t lastDirtyCellCount_ = 0U;
};

} // namespace derivean::render::sparseSdf
