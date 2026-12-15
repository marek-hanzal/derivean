#pragma once

#include "planet/service/PlanetControl.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "thermal-globe/service/ThermalGlobeStorageBuffers.hpp"

namespace derivean::application {

// Desktop-thread owner of the orbital globe & space sky GPU state.
struct DesktopScene {
    PlanetControl planet;
    PlanetControl::Frame prepared;
    render::world::SpaceSkyTextures skyTextures;
    render::world::ThermalGlobeStorageBuffers globeBuffers;
    bool renderResourcesInitialized = false;

    void releaseRenderResources() noexcept {
        globeBuffers.release();
        skyTextures.release();
        renderResourcesInitialized = false;
    }
};

} // namespace derivean::application
