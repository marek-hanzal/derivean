#pragma once

#include "planet-surface/fn/CachePlanetSurfaceExposureMetering.hpp"
#include "planet-surface/schema/PlanetSurfacePreparedFrame.hpp"
#include "planet-surface/service/OceanWaveFieldTextures.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "space-sky/schema/SpaceSkyLayout.hpp"
#include "surface-clipmap/service/SurfaceLightingClipmap.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include "world/schema/CameraExposureAdaptationState.hpp"

#include <SDL3/SDL_gpu.h>
#include <chrono>
#include <memory>

namespace derivean::render::world {

// Creates the performance-core worker queue sized for unified CDLOD terrain tile baking and lighting clipmap updates.
[[nodiscard]] std::unique_ptr<core::WorkQueue> createPlanetSurfaceWorkQueue();

// Evaluates frame timings, explorer view, adapted physical exposure, surface/sky uniforms, ocean wave field, and
// updates the 4-ring GPU lighting clipmap.
[[nodiscard]] bool preparePlanetSurfaceFrame(
    SDL_GPUCommandBuffer* commandBuffer, const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
    float aspectRatio, const SpaceSkyLayout& skyLayout, const engine::surfaceExplorer::SurfaceRelief* relief,
    const PlanetSurfaceDrawOptions& options, core::WorkQueue* workQueue, SurfaceLightingClipmap& surfaceClipmap,
    OceanWaveFieldTextures& oceanWaveFieldTextures, CameraExposureAdaptationState& exposureAdaptationState,
    detail::CachedSurfaceExposureMetering& cachedExposureMetering,
    std::chrono::steady_clock::time_point& displayClockOrigin, bool& hasDisplayClockOrigin,
    std::chrono::steady_clock::time_point& lastExposureFrameTimestamp, bool& hasExposureFrameTimestamp,
    float& lastTargetCameraExposureScaleOut, float& lastCameraExposureScaleOut,
    PlanetSurfacePreparedFrame& preparedFrameOut);

} // namespace derivean::render::world
