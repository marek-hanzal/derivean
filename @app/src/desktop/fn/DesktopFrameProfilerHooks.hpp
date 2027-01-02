#pragma once

#include "frame-profiler/constant/FrameProfilerConstants.hpp"
#include "frame-profiler/service/FrameAllocationTracker.hpp"
#include "frame-profiler/service/ScopedFrameProfilerZone.hpp"
#include "planet-surface/schema/PlanetSurfaceRendererTelemetry.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"

#include <SDL3/SDL_stdinc.h>
#include <cstddef>
#include <cstdlib>

namespace derivean::application {
namespace detail {

#if DERIVEAN_ENABLE_FRAME_PROFILER
[[nodiscard]] inline void* trackedProfilerSdlAllocate(std::size_t byteCount) {
    engine::frameProfiler::recordExternalHeapAllocation(byteCount);
    return std::malloc(byteCount);
}

[[nodiscard]] inline void* trackedProfilerSdlZeroAllocate(std::size_t elementCount, std::size_t elementBytes) {
    engine::frameProfiler::recordExternalHeapAllocation(elementCount * elementBytes);
    return std::calloc(elementCount, elementBytes);
}

[[nodiscard]] inline void* trackedProfilerSdlReallocate(void* existingPointer, std::size_t byteCount) {
    engine::frameProfiler::recordExternalHeapAllocation(byteCount);
    return std::realloc(existingPointer, byteCount);
}

inline void trackedProfilerSdlDeallocate(void* memoryPointer) {
    std::free(memoryPointer);
}
#endif

} // namespace detail

// Installs SDL memory callbacks before SDL_Init so per-frame SDL allocations are included in mallocCountPerFrame.
// Compiles to a zero-instruction no-op when DERIVEAN_ENABLE_FRAME_PROFILER == 0.
[[nodiscard]] inline bool installDesktopSdlAllocationTracking() noexcept {
#if DERIVEAN_ENABLE_FRAME_PROFILER
    return SDL_SetMemoryFunctions(&detail::trackedProfilerSdlAllocate, &detail::trackedProfilerSdlZeroAllocate,
                                  &detail::trackedProfilerSdlReallocate, &detail::trackedProfilerSdlDeallocate);
#else
    return true;
#endif
}

// Ingests existing PlanetSurfaceRenderer & PlanetSurfaceRendererTelemetry GPU pass timings into the unified frame
// profiler snapshot without touching @render internals or adding runtime overhead when disabled.
inline void recordDesktopSurfaceGpuProfilerZones(
    const render::world::PlanetSurfaceRenderer& surfaceRenderer,
    const render::world::PlanetSurfaceRendererTelemetry& surfaceTelemetry) noexcept {
#if DERIVEAN_ENABLE_FRAME_PROFILER
    const auto recordPositiveGpuZone = [](engine::frameProfiler::FrameProfilerZoneDescriptor descriptor,
                                          double durationMilliseconds) noexcept {
        if (durationMilliseconds > 0.0) {
            engine::frameProfiler::recordGpuZoneDurationMilliseconds(descriptor, durationMilliseconds);
        }
    };
    using engine::frameProfiler::FrameProfilerZoneDomain;
    using engine::frameProfiler::makeCompileTimeZoneDescriptor;

    recordPositiveGpuZone(makeCompileTimeZoneDescriptor("GpuVirtualShadowMaps", FrameProfilerZoneDomain::Gpu),
                          surfaceRenderer.virtualShadowMapRenderer().lastEncodeMilliseconds());
    recordPositiveGpuZone(makeCompileTimeZoneDescriptor("GpuVisibilityBuffer", FrameProfilerZoneDomain::Gpu),
                          surfaceRenderer.lastVisibilityPassEncodeMilliseconds());
    recordPositiveGpuZone(makeCompileTimeZoneDescriptor("GpuVisibilityResolve", FrameProfilerZoneDomain::Gpu),
                          surfaceRenderer.lastVisibilityResolveEncodeMilliseconds());
    recordPositiveGpuZone(makeCompileTimeZoneDescriptor("GpuDeferredShading", FrameProfilerZoneDomain::Gpu),
                          surfaceRenderer.lastDeferredShadingEncodeMilliseconds());
    recordPositiveGpuZone(makeCompileTimeZoneDescriptor("GpuVirtualTerrainTexturing", FrameProfilerZoneDomain::Gpu),
                          surfaceTelemetry.virtualTerrainTexturing.svtPassMilliseconds);
    recordPositiveGpuZone(makeCompileTimeZoneDescriptor("GpuVisibilityBitmaskOcclusion", FrameProfilerZoneDomain::Gpu),
                          surfaceTelemetry.visibilityBitmaskOcclusionPassMilliseconds);
    recordPositiveGpuZone(makeCompileTimeZoneDescriptor("GpuEpipolarGodRays", FrameProfilerZoneDomain::Gpu),
                          surfaceTelemetry.epipolarGodRaysPassMilliseconds);
    recordPositiveGpuZone(makeCompileTimeZoneDescriptor("GpuHorizonPanoramaSlice", FrameProfilerZoneDomain::Gpu),
                          surfaceTelemetry.horizonPanoramaSlicePassMilliseconds);
    recordPositiveGpuZone(makeCompileTimeZoneDescriptor("GpuHorizonPanoramaComposite", FrameProfilerZoneDomain::Gpu),
                          surfaceTelemetry.horizonPanoramaCompositeMilliseconds);
    recordPositiveGpuZone(makeCompileTimeZoneDescriptor("GpuTemporalSuperResolution", FrameProfilerZoneDomain::Gpu),
                          surfaceTelemetry.temporalSuperResolution.lastFrameGpuMilliseconds);
    recordPositiveGpuZone(makeCompileTimeZoneDescriptor("GpuAdaptiveTerrainQuadtree", FrameProfilerZoneDomain::Gpu),
                          surfaceRenderer.adaptiveTerrainRenderer().lastBuildEncodeMilliseconds());
    recordPositiveGpuZone(makeCompileTimeZoneDescriptor("GpuFluidSynthesis", FrameProfilerZoneDomain::Gpu),
                          surfaceRenderer.gpuFluidRenderer().lastSynthesisEncodeMilliseconds());
    recordPositiveGpuZone(makeCompileTimeZoneDescriptor("GpuLightingClipmap", FrameProfilerZoneDomain::Gpu),
                          surfaceRenderer.lastClipmapUpdateMilliseconds());
    recordPositiveGpuZone(makeCompileTimeZoneDescriptor("GpuGeometryUpload", FrameProfilerZoneDomain::Gpu),
                          surfaceRenderer.lastGpuUploadMilliseconds());
    recordPositiveGpuZone(makeCompileTimeZoneDescriptor("GpuSurfaceEncodeTotal", FrameProfilerZoneDomain::Gpu),
                          surfaceTelemetry.lastGpuEncodeMilliseconds);
#else
    static_cast<void>(surfaceRenderer);
    static_cast<void>(surfaceTelemetry);
#endif
}

} // namespace derivean::application
