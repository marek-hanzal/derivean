#pragma once

#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "planet/service/PlanetControl.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "thermal-globe/service/ThermalGlobeStorageBuffers.hpp"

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
        planet.setLiveMesoInspectionSamplerProvider({});
    }

    DesktopScene(const DesktopScene&) = delete;
    DesktopScene& operator=(const DesktopScene&) = delete;

    PlanetControl planet;
    PlanetControl::Frame prepared;
    render::world::SpaceSkyTextures skyTextures;
    render::world::ThermalGlobeStorageBuffers globeBuffers;
    render::world::PlanetSurfaceRenderer surfaceRenderer;
    bool renderResourcesInitialized = false;

    void releaseRenderResources() noexcept {
        planet.setLiveMesoInspectionSamplerProvider({});
        surfaceRenderer.release();
        globeBuffers.release();
        skyTextures.release();
        renderResourcesInitialized = false;
    }
};

} // namespace derivean::application
