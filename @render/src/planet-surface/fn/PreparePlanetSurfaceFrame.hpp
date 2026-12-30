#pragma once

#include "planet-surface/fn/CachePlanetSurfaceExposureMetering.hpp"
#include "planet-surface/schema/PlanetSurfacePreparedFrame.hpp"
#include "planet-surface/service/OceanWaveFieldTextures.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "space-sky/schema/SpaceSkyLayout.hpp"
#include "sparse-sdf/service/SparseSignedDistanceRenderer.hpp"
#include "surface-clipmap/service/SurfaceLightingClipmap.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include "world/schema/CameraExposureAdaptationState.hpp"

#include <SDL3/SDL_gpu.h>
#include <chrono>
#include <memory>

namespace derivean::render::world {

// Creates the performance-core worker queue sized for ColumnContextClipmap updates and near-field clutter streaming.
[[nodiscard]] std::unique_ptr<core::WorkQueue> createPlanetSurfaceWorkQueue();

// Evaluates frame timings, explorer view, adapted physical exposure, base surface/sky/magma uniforms, and ocean wave
// field textures before updating the unified ColumnContextClipmap.
[[nodiscard]] bool preparePlanetSurfaceFrame(
    SDL_GPUCommandBuffer* commandBuffer, const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
    float aspectRatio, const SpaceSkyLayout& skyLayout, const engine::surfaceExplorer::SurfaceRelief* relief,
    const PlanetSurfaceDrawOptions& options, core::WorkQueue* workQueue, OceanWaveFieldTextures& oceanWaveFieldTextures,
    PlanetSurfaceClockAndExposureState& clockAndExposure, PlanetSurfacePreparedFrame& preparedFrameOut);

// Updates the 4-ring GPU SurfaceLightingClipmap directly from the shared ColumnContextClipmap and populates regional
// weathering and valley haze uniforms on preparedFrameInOut.
[[nodiscard]] bool updatePlanetSurfaceClipmapAndWeathering(
    SDL_GPUCommandBuffer* commandBuffer, const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
    const engine::surfaceExplorer::SurfaceRelief* relief, const PlanetSurfaceDrawOptions& options,
    const sparseSdf::SparseSignedDistanceRenderer& sparseSignedDistanceRenderer, SurfaceLightingClipmap& surfaceClipmap,
    PlanetSurfaceClockAndExposureState& clockAndExposure, PlanetSurfacePreparedFrame& preparedFrameInOut);

} // namespace derivean::render::world
