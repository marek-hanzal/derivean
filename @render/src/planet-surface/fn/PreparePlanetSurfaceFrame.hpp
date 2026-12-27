#pragma once

#include "planet-surface/schema/PlanetSurfacePreparedFrame.hpp"
#include "planet-surface/service/OceanWaveFieldTextures.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "space-sky/schema/SpaceSkyLayout.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkCullingCache.hpp"
#include "surface-chunk-stream/schema/SurfaceChunkStream.hpp"
#include "surface-clipmap/service/SurfaceLightingClipmap.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include "world/schema/CameraExposureAdaptationState.hpp"

#include <SDL3/SDL_gpu.h>
#include <chrono>
#include <glm/vec4.hpp>
#include <memory>
#include <span>
#include <vector>

namespace derivean::render::world {

// Creates the performance-core worker queue sized for planet-surface remeshing and clipmap baking.
[[nodiscard]] std::unique_ptr<core::WorkQueue> createPlanetSurfaceWorkQueue();

// Partitions visible surface chunks into static and local-flow-overlapping dynamic candidates.
void partitionVisibleSurfaceChunksByLocalFlow(std::span<const glm::vec4> visibleChunks,
                                              const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& activeFlow,
                                              const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                              double radiusMeters, std::vector<glm::vec4>& staticChunksOut,
                                              std::vector<glm::vec4>& dynamicCandidatesOut);

// Collects camera-independent 360-degree static surface chunks within volumetric cutoff radius, excluding chunks
// overlapped by an active local surface flow patch.
void collectVolumetricStaticCandidateChunks(const engine::surfaceExplorer::SurfaceChunkStream& stream,
                                            const engine::surfaceExplorer::LocalSurfaceFlowSnapshot* activeFlow,
                                            const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                            double radiusMeters, std::vector<glm::vec4>& volumetricCandidateChunksOut);

// Evaluates frame timings, explorer view, visible surface chunks, adapted physical exposure, surface/sky uniforms,
// and updates the 4-ring GPU lighting clipmap.
[[nodiscard]] bool preparePlanetSurfaceFrame(
    SDL_GPUCommandBuffer* commandBuffer, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceChunkStream& stream, double radiusMeters, float aspectRatio,
    const SpaceSkyLayout& skyLayout, const engine::surfaceExplorer::SurfaceRelief* relief,
    const PlanetSurfaceDrawOptions& options, core::WorkQueue* workQueue, SurfaceChunkCullingCache& cullingCache,
    SurfaceLightingClipmap& surfaceClipmap, OceanWaveFieldTextures& oceanWaveFieldTextures,
    CameraExposureAdaptationState& exposureAdaptationState, std::chrono::steady_clock::time_point& displayClockOrigin,
    bool& hasDisplayClockOrigin, std::chrono::steady_clock::time_point& lastExposureFrameTimestamp,
    bool& hasExposureFrameTimestamp, float& lastTargetCameraExposureScaleOut, float& lastCameraExposureScaleOut,
    std::vector<glm::vec4>& visibleChunksOut, PlanetSurfacePreparedFrame& preparedFrameOut);

} // namespace derivean::render::world
