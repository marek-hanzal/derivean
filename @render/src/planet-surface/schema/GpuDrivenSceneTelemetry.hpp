#pragma once

#include <cstdint>

namespace derivean::render::world {

// Per-frame GPU-driven indirect rendering and conservative Hi-Z occlusion telemetry (Uludag 2014; Karis, Stubbe &
// Wihlidal 2021; docs/credits.md). CPU draw encode & draw-call counters update every frame with zero GPU sync;
// GPU leaf/meshlet cull counters populate when synchronizeGpuDrivenTelemetry() is invoked by diagnostics/tests.
struct GpuDrivenSceneTelemetry {
    double cpuDrawEncodeMilliseconds = 0.0;
    std::uint32_t totalIndirectDrawCalls = 0U;
    std::uint32_t totalDirectDrawCalls = 0U;
    std::uint32_t totalIndirectComputeDispatches = 0U;
    std::uint32_t activeTerrainLeafCount = 0U;
    std::uint32_t cameraVisibleTerrainLeafCount = 0U;
    std::uint32_t hardwareRasterizedMeshletCount = 0U;
    std::uint32_t softwareRasterizedMeshletCount = 0U;
    std::uint32_t hizCulledTerrainLeafCount = 0U;
    std::uint32_t hizCulledFluidMeshletCount = 0U;
    bool usedPreviousFrameHiZForTerrain = false;
    bool usedPreviousFrameHiZForOpaqueFluid = false;
    bool usedCurrentFrameHiZForTranslucentFluid = false;
    bool gpuCountersSynchronized = false;
};

} // namespace derivean::render::world
