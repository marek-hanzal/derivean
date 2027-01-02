#pragma once

#include "render-graph/schema/TransientPoolTelemetry.hpp"
#include "temporal-super-resolution/schema/TemporalSuperResolutionTelemetry.hpp"
#include "unified-fluid/schema/UnifiedFluidTelemetry.hpp"
#include "virtual-terrain-texturing/schema/VirtualTerrainTexturingTelemetry.hpp"

#include <cstdint>

namespace derivean::render::world {

// Read-only snapshot of live surface renderer occupancy, TSR/DRS state, and GPU command-encoding telemetry.
struct PlanetSurfaceRendererTelemetry {
    std::uint32_t brickPoolUsedCount = 0U;
    std::uint32_t brickPoolCapacityCount = 0U;
    std::uint32_t activeMeshletCount = 0U;
    std::uint32_t activeSurfelBrickCount = 0U;
    std::uint32_t activeSurfelCount = 0U;
    double lastGpuEncodeMilliseconds = 0.0;
    double horizonPanoramaSlicePassMilliseconds = 0.0;
    double horizonPanoramaCompositeMilliseconds = 0.0;
    std::uint32_t horizonPanoramaCompletedSlices = 0U;
    std::uint32_t horizonPanoramaActivePixelCount = 0U;
    double visibilityBitmaskOcclusionPassMilliseconds = 0.0;
    bool visibilityBitmaskOcclusionEnabled = false;
    double radianceCascadesPassMilliseconds = 0.0;
    bool radianceCascadesEnabled = false;
    double epipolarGodRaysPassMilliseconds = 0.0;
    double epipolarRaymarchedSampleFraction = 0.0;
    bool epipolarGodRaysActive = false;
    double volumetricFogPassMilliseconds = 0.0;
    std::uint32_t volumetricFogActiveLocalLightCount = 0U;
    bool volumetricFogActive = false;
    bool volumetricFogTemporalReprojected = false;
    double auroraAirglowEncodeMilliseconds = 0.0;
    bool auroraAirglowActive = false;
    std::uint32_t coarseVrsTileCount = 0U;
    std::uint32_t fullRateTileCount = 0U;
    double coarseVrsCoverageFraction = 0.0;
    double vrsPassMilliseconds = 0.0;
    bool variableRateShadingEnabled = false;
    std::uint32_t asyncComputeOverlappedPassCount = 0U;
    std::uint32_t eliminatedComputeBarrierCount = 0U;
    std::uint32_t asyncComputeCommandBufferCount = 0U;
    bool asyncComputeOverlapEnabled = false;
    temporalSuperResolution::TemporalSuperResolutionTelemetry temporalSuperResolution{};
    virtualTerrainTexturing::VirtualTerrainTexturingTelemetry virtualTerrainTexturing{};
    renderGraph::TransientPoolTelemetry renderGraphTransientPool{};
    unifiedFluid::UnifiedFluidTelemetry unifiedFluid{};
};

} // namespace derivean::render::world
