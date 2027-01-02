#pragma once

#include "desktop/fn/DrawDesktopSurfaceScene.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "frame-capture/service/PresentedFrame.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <utility>

namespace derivean::application::planetTour {

// Renders one clean, HUD-free 3D planetary surface frame into PresentedFrame via the exact production
// PlanetControl -> drawDesktopSurfaceScene -> PlanetSurfaceRenderer -> collision-bubble synchronization path.
[[nodiscard]] inline bool renderCleanSurfaceFrame(render::device::GraphicsDevice& graphicsDevice,
                                                  PresentedFrame& presentedFrame, DesktopScene& scene,
                                                  std::uint32_t widthPixels, std::uint32_t heightPixels) {
    SDL_GPUDevice* const gpuDevice = graphicsDevice.deviceHandle();
    if (gpuDevice == nullptr || widthPixels == 0U || heightPixels == 0U) {
        return false;
    }
    if (!scene.renderResourcesInitialized) {
        if (!scene.skyTextures.initialize(graphicsDevice) || !scene.globeBuffers.initialize(graphicsDevice) ||
            !scene.surfaceRenderer.initialize(graphicsDevice)) {
            scene.releaseRenderResources();
            return false;
        }
        scene.renderResourcesInitialized = true;
    }

    scene.planet.resizeViewport(widthPixels, heightPixels, 1.0f, false);
    auto preparedCandidate = scene.planet.prepare(false);
    if (!preparedCandidate || !(*preparedCandidate)) {
        return false;
    }
    if (*preparedCandidate != scene.prepared) {
        scene.planet.retireOffMainThread(std::move(scene.prepared));
        scene.prepared = std::move(*preparedCandidate);
    }

    if (auto previousIdentity = presentedFrame.invalidate()) {
        scene.planet.retireOffMainThread(std::move(previousIdentity->planet));
    }
    SDL_GPUTexture* const screenTarget =
        presentedFrame.prepare(gpuDevice, graphicsDevice.swapchainFormat(), widthPixels, heightPixels);
    if (screenTarget == nullptr) {
        return false;
    }

    SDL_GPUCommandBuffer* const commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
    if (commandBuffer == nullptr) {
        return false;
    }

    const bool surfaceDrawn =
        drawDesktopSurfaceScene(graphicsDevice, commandBuffer, screenTarget, widthPixels, heightPixels, scene);

    bool submitted = false;
    const auto submitFrame = [&](bool accepted) {
        submitted = SDL_SubmitGPUCommandBuffer(commandBuffer);
        return accepted && surfaceDrawn && submitted;
    };

    FrameIdentity identity{false};
    identity.frameNumber = scene.planet.publish(scene.prepared, true, submitFrame);
    scene.globeBuffers.finishSubmission(submitted);
    scene.surfaceRenderer.finishSubmission(submitted);
    scene.planet.updateLocalSignedDistanceCollisionField(scene.surfaceRenderer.latestCollisionField());
    if (!submitted || !surfaceDrawn) {
        return false;
    }

    identity.planet = scene.prepared;
    identity.viewport = scene.prepared->viewport;
    if (auto previousIdentity = presentedFrame.publish(std::move(identity))) {
        scene.planet.retireOffMainThread(std::move(previousIdentity->planet));
    }
    return true;
}

} // namespace derivean::application::planetTour
