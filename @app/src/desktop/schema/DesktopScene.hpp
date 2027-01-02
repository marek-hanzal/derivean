#pragma once

#include "desktop/schema/DesktopDisplayOutputTelemetry.hpp"
#include "desktop/schema/DesktopFramePacingTelemetry.hpp"
#include "pipeline-cache/service/PipelinePrewarmScheduler.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "planet/service/PlanetControl.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "thermal-globe/service/ThermalGlobeStorageBuffers.hpp"

#include <chrono>

namespace derivean::application {

// Desktop-thread owner of the orbital globe, 3D voxel surface, and space sky GPU state.
struct DesktopScene {
    DesktopScene() {
        surfaceRenderer.setSharedWorkQueue(planet.sharedInteractiveWorkQueue());
        planet.setLiveMesoInspectionSamplerProvider([this]() noexcept {
            return surfaceRenderer.liveMesoInspectionSampler();
        });
    }

    ~DesktopScene() {
        releaseRenderResources();
    }

    DesktopScene(const DesktopScene&) = delete;
    DesktopScene& operator=(const DesktopScene&) = delete;

    PlanetControl planet;
    PlanetControl::Frame prepared;
    render::world::SpaceSkyTextures skyTextures;
    render::world::ThermalGlobeStorageBuffers globeBuffers;
    render::world::PlanetSurfaceRenderer surfaceRenderer;
    render::pipelineCache::PipelinePrewarmScheduler pipelinePrewarmScheduler;
    bool renderResourcesInitialized = false;
    bool hasLastSurfaceSubmissionClock = false;
    std::chrono::steady_clock::time_point lastSurfaceSubmissionClock{};
    DesktopFramePacingTelemetry framePacingTelemetry{};
    DesktopDisplayOutputTelemetry displayOutputTelemetry{};
    double unthrottledActiveTargetFrameRateHertz = 60.0;

    void releaseRenderResources() noexcept {
        pipelinePrewarmScheduler.cancelAndWait();
        planet.setLiveMesoInspectionSamplerProvider({});
        surfaceRenderer.release();
        globeBuffers.release();
        skyTextures.release();
        renderResourcesInitialized = false;
        hasLastSurfaceSubmissionClock = false;
    }
};

} // namespace derivean::application
