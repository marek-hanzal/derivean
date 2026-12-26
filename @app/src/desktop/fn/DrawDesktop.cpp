#include "desktop/fn/DrawDesktop.hpp"

#include "desktop/schema/DesktopScene.hpp"
#include "hdr-bloom/constant/HdrBloomSettings.hpp"
#include "input/viewport/fn/DesktopViewportMetrics.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "thermal-globe/fn/DrawThermalGlobe.hpp"

#include <chrono>
#include <utility>

namespace derivean::application {
namespace {

bool ensureSceneRenderResources(render::device::GraphicsDevice& graphicsDevice, DesktopScene& scene) {
    if (scene.renderResourcesInitialized) {
        return true;
    }
    if (!scene.skyTextures.initialize(graphicsDevice) || !scene.globeBuffers.initialize(graphicsDevice) ||
        !scene.surfaceRenderer.initialize(graphicsDevice)) {
        scene.releaseRenderResources();
        return false;
    }
    scene.renderResourcesInitialized = true;
    return true;
}

bool prepareScene(DesktopScene& scene, ui::DiagnosticHud& desktop, bool allowAsynchronousPreparation) {
    const float density = desktop.displayDensityScale();
    const bool guide = desktop.helpVisible() && desktop.helpVisible(scene.planet.read().runIdentity);
    scene.planet.resizeViewport(desktop.widthPixels(), desktop.heightPixels(), density, guide);
    auto candidate = scene.planet.prepare(allowAsynchronousPreparation);
    if (!candidate) {
        return SDL_SetError("Could not prepare planet frame: %s", candidate.error().c_str());
    }
    if (*candidate == scene.prepared) {
        return true;
    }
    scene.planet.retireOffMainThread(std::move(scene.prepared));
    scene.prepared = std::move(*candidate);
    desktop.updatePlanet(*scene.prepared);
    return true;
}

bool clearTarget(SDL_GPUCommandBuffer* commands, SDL_GPUTexture* screen) {
    SDL_GPUColorTargetInfo target{};
    target.texture = screen;
    target.clear_color = {0.012f, 0.016f, 0.022f, 1.0f};
    target.load_op = SDL_GPU_LOADOP_CLEAR;
    target.store_op = SDL_GPU_STOREOP_STORE;
    SDL_GPURenderPass* pass = SDL_BeginGPURenderPass(commands, &target, 1U, nullptr);
    if (!pass) {
        return false;
    }
    SDL_EndGPURenderPass(pass);
    return true;
}

bool drawOrbitalScene(render::device::GraphicsDevice& graphicsDevice, SDL_GPUCommandBuffer* commands,
                      SDL_GPUTexture* screen, std::uint32_t width, std::uint32_t height, DesktopScene& scene,
                      bool planetVisible) {
    if (!ensureSceneRenderResources(graphicsDevice, scene)) {
        return false;
    }
    SDL_GPUGraphicsPipeline* pipeline =
        render::world::acquireThermalGlobePipeline(graphicsDevice, graphicsDevice.swapchainFormat());
    if (pipeline == nullptr) {
        return false;
    }

    const auto& frame = *scene.prepared;
    const bool drawPlanetGlobe = planetVisible && frame.surfaceMap != nullptr;
    if (drawPlanetGlobe && frame.surface.active && !frame.surface.mapOverlayOpen) {
        SDL_GPUTexture* depthTarget = graphicsDevice.prepareDepthTarget(width, height);
        if (depthTarget == nullptr) {
            return false;
        }
        const bool landingGenerationChanged =
            !scene.surfaceRenderer.matchesCommittedLandingGeneration(frame.surface.surfaceLandingGeneration);
        scene.surfaceRenderer.setSurfaceLandingGeneration(frame.surface.surfaceLandingGeneration);
        const render::world::PlanetSurfaceDrawOptions options{
            .daylightEnabled = frame.view.daylight,
            .waterRenderingVisible = frame.surface.waterRenderingVisible,
            .allowProgressiveChunkStreaming = true,
            .allowStaggeredClipmapReset = !landingGenerationChanged,
            .flashlightMode = frame.surface.flashlightMode,
            .surfaceAtmosphericPressureScale = static_cast<float>(frame.surfaceMap->surfaceAtmosphericPressureScale),
            .atmosphericScaleHeightMeters = static_cast<float>(frame.surfaceMap->atmosphericScaleHeightMeters),
            .atmosphericOptics = frame.surfaceMap->atmosphericOptics,
            .viewport = frame.viewport,
            .dynamicVoxels =
                frame.surface.dynamicVoxels
                    ? std::span<const engine::surfaceBolides::DynamicSurfaceVoxelInstance>{*frame.surface.dynamicVoxels}
                    : std::span<const engine::surfaceBolides::DynamicSurfaceVoxelInstance>{},
            .volumetricPlumes =
                frame.surface.volumetricPlumes
                    ? std::span<const engine::seismicMechanics::VolumetricPlumeInstance>{*frame.surface
                                                                                              .volumetricPlumes}
                    : std::span<const engine::seismicMechanics::VolumetricPlumeInstance>{},
            .seismicCameraDisplacementChartMeters = frame.surface.seismicCameraDisplacementChartMeters,
        };
        const bool drawn = scene.surfaceRenderer.draw(
            commands, screen, depthTarget, scene.skyTextures, frame.surface.explorer, frame.surface.chunkStream,
            frame.surfaceMap->meanSurfaceRadiusMeters, static_cast<float>(frame.aspectRatio), frame.spaceSky,
            frame.surface.relief.get(), options);
        if (drawn) {
            scene.planet.recordSurfaceRenderStats(scene.surfaceRenderer.visibleChunkCount(),
                                                  scene.surfaceRenderer.heightfieldChunkCount());
        }
        return drawn;
    }

    const auto& effectiveView = frame.view;
    const auto cameraState = engine::planetView::toCameraState(effectiveView);
    const auto overlayMode = engine::planetView::toOverlayMode(effectiveView.layer);
    const auto vectorOverlayMode = effectiveView.vectorOverlay;
    const float meanTemperature =
        drawPlanetGlobe ? static_cast<float>(frame.surfaceMap->meanSurfaceTemperatureKelvin) : 0.0f;
    const auto marker = (drawPlanetGlobe && frame.surface.active) ? frame.surface.playerMarker : std::nullopt;

    const bool useOrbitalHdrBloom =
        !drawPlanetGlobe || (!cameraState.orbitalFlatMapEnabled &&
                             overlayMode == engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface &&
                             !effectiveView.showGrid && vectorOverlayMode == engine::camera::VectorOverlayMode::None);
    SDL_GPUTexture* hdrSceneTarget =
        useOrbitalHdrBloom ? scene.surfaceRenderer.hdrBloomPostProcess().prepareSceneTarget(width, height) : nullptr;
    SDL_GPUGraphicsPipeline* hdrPipeline =
        hdrSceneTarget != nullptr
            ? render::world::acquireThermalGlobePipeline(graphicsDevice, render::world::hdrSceneTextureFormat)
            : nullptr;
    const bool drawWithHdrBloom = hdrSceneTarget != nullptr && hdrPipeline != nullptr;
    SDL_GPUTexture* activeTarget = drawWithHdrBloom ? hdrSceneTarget : screen;
    SDL_GPUGraphicsPipeline* activePipeline = drawWithHdrBloom ? hdrPipeline : pipeline;

    if (drawPlanetGlobe) {
        if (!render::world::drawThermalGlobe(commands, activeTarget, activePipeline, scene.skyTextures,
                                             scene.globeBuffers, cameraState, static_cast<float>(frame.aspectRatio),
                                             meanTemperature, 1.0f, frame.spaceSky, marker, frame.surfaceMap.get(),
                                             overlayMode, effectiveView.showGrid, vectorOverlayMode, false,
                                             frame.viewport, drawWithHdrBloom, effectiveView.showContours)) {
            return false;
        }
        return !drawWithHdrBloom || scene.surfaceRenderer.hdrBloomPostProcess().applyBloomAndResolve(
                                        commands, screen, graphicsDevice.swapchainFormat(), frame.viewport);
    }

    // Welcome/setup screen: render full Space Sky (stars, Milky Way, Sun, PSI corona, Moon) behind HUD.
    const float fullAspect = height > 0U ? (static_cast<float>(width) / static_cast<float>(height)) : 1.6f;
    if (!render::world::drawThermalGlobe(commands, activeTarget, activePipeline, scene.skyTextures, scene.globeBuffers,
                                         cameraState, fullAspect, 0.0f, 1.0f, frame.spaceSky, std::nullopt, nullptr,
                                         engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface, false,
                                         engine::camera::VectorOverlayMode::None, false, std::nullopt, drawWithHdrBloom,
                                         false)) {
        return false;
    }
    return !drawWithHdrBloom || scene.surfaceRenderer.hdrBloomPostProcess().applyBloomAndResolve(
                                    commands, screen, graphicsDevice.swapchainFormat());
}

} // namespace

DesktopFrameResult drawDesktop(render::device::GraphicsDevice& graphicsDevice, ui::DiagnosticHud& desktop,
                               PresentedFrame* capture, DesktopScene* scene) {
    const auto frameStarted = std::chrono::steady_clock::now();
    SDL_GPUDevice* device = graphicsDevice.deviceHandle();
    SDL_Window* window = graphicsDevice.windowHandle();
    if (!device) {
        return DesktopFrameResult::Failed;
    }
    if (window) {
        const auto viewport = input::readDesktopViewport(window);
        if (!viewport) {
            return DesktopFrameResult::Retry;
        }
        desktop.resizeViewport(viewport->pixelWidth, viewport->pixelHeight,
                               input::computeWindowPixelDensity(*viewport));
    }
    if (scene && !prepareScene(*scene, desktop, window != nullptr)) {
        return DesktopFrameResult::Failed;
    }

    PresentedFrame temporary;
    auto& frame = capture ? *capture : temporary;
    const std::uint32_t width = desktop.widthPixels();
    const std::uint32_t height = desktop.heightPixels();
    const bool visible = scene && !desktop.setupVisible();

    if (auto previousIdentity = frame.invalidate(); previousIdentity && scene) {
        scene->planet.retireOffMainThread(std::move(previousIdentity->planet));
    }
    SDL_GPUTexture* screen = frame.prepare(device, graphicsDevice.swapchainFormat(), width, height);
    if (!screen) {
        return DesktopFrameResult::Retry;
    }

    SDL_GPUCommandBuffer* commands = SDL_AcquireGPUCommandBuffer(device);
    if (!commands) {
        return DesktopFrameResult::Failed;
    }

    const bool backgroundDrawn = (scene && visible)
                                     ? drawOrbitalScene(graphicsDevice, commands, screen, width, height, *scene, true)
                                     : clearTarget(commands, screen);
    const bool drawn = backgroundDrawn && desktop.renderOverlay(commands, screen);

    using Presentation = PresentedFrame::Presentation;
    FrameIdentity identity{desktop.inspectorVisible()};
    auto presentation = Presentation::unavailable;
    bool submitted = false;
    const auto submit = [&](bool accepted) {
        if (accepted && drawn) {
            presentation = frame.present(commands, window);
        }
        submitted = SDL_SubmitGPUCommandBuffer(commands);
        return submitted && presentation == Presentation::complete;
    };

    if (scene) {
        identity.frameNumber = scene->planet.publish(scene->prepared, visible, submit);
        scene->globeBuffers.finishSubmission(submitted);
        scene->surfaceRenderer.finishSubmission(submitted);
    } else {
        submit(true);
    }
    const auto frameSubmitted = std::chrono::steady_clock::now();
    desktop.finishFrameSubmission(submitted);

    if (!submitted || presentation == Presentation::failed) {
        return DesktopFrameResult::Failed;
    }
    if (presentation != Presentation::complete) {
        if (scene && presentation == Presentation::stretched) {
            scene->planet.invalidatePresentation();
        }
        return DesktopFrameResult::Retry;
    }
    if (scene && visible && scene->prepared && scene->prepared->surfaceMap != nullptr) {
        identity.planet = scene->prepared;
        identity.viewport = scene->prepared->viewport;
        identity.frameMilliseconds = std::chrono::duration<double, std::milli>(frameSubmitted - frameStarted).count();
    }
    if (auto previousIdentity = frame.publish(std::move(identity)); previousIdentity && scene) {
        scene->planet.retireOffMainThread(std::move(previousIdentity->planet));
    }
    return DesktopFrameResult::Complete;
}

} // namespace derivean::application
