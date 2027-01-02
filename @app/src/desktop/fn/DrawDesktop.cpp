// Cohesive desktop frame orchestration, scene preparation, orbital/surface draw dispatch, HUD overlay, and
// swapchain presentation with scoped frame profiler zones (313 lines).
#include "desktop/fn/DrawDesktop.hpp"

#include "desktop/fn/DesktopFrameProfilerHooks.hpp"
#include "desktop/fn/DrawDesktopDirectSwapchain.hpp"
#include "desktop/fn/DrawDesktopSurfaceScene.hpp"
#include "desktop/fn/RecordDesktopPerformanceOverlay.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "device/fn/ResolveBackdropClearColor.hpp"
#include "filmic-post-process/constant/FilmicPostProcessSettings.hpp"
#include "frame-profiler/service/ScopedFrameProfilerZone.hpp"
#include "input/viewport/fn/DesktopViewportMetrics.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "thermal-globe/fn/DrawThermalGlobe.hpp"
#include "world/fn/PhysicalCameraExposure.hpp"

#include "planet/service/PlanetControl.hpp"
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

thread_local const render::device::SwapchainColorSpaceConfiguration* activeDesktopClearDisplayOutput = nullptr;

struct ScopedDesktopClearDisplayOutput {
    const render::device::SwapchainColorSpaceConfiguration* previousDisplayOutput = nullptr;

    explicit ScopedDesktopClearDisplayOutput(
        const render::device::SwapchainColorSpaceConfiguration& displayOutput) noexcept
        : previousDisplayOutput(activeDesktopClearDisplayOutput) {
        activeDesktopClearDisplayOutput = &displayOutput;
    }

    ~ScopedDesktopClearDisplayOutput() {
        activeDesktopClearDisplayOutput = previousDisplayOutput;
    }
};

bool clearTarget(SDL_GPUCommandBuffer* commands, SDL_GPUTexture* screen) {
    const render::device::SwapchainColorSpaceConfiguration displayOutput =
        activeDesktopClearDisplayOutput != nullptr ? *activeDesktopClearDisplayOutput
                                                   : render::device::SwapchainColorSpaceConfiguration{};
    constexpr SDL_FColor desktopBackdropSrgbColor{0.012f, 0.016f, 0.022f, 1.0f};
    SDL_GPUColorTargetInfo target{};
    target.texture = screen;
    target.clear_color = render::device::resolveBackdropClearColorForDisplayOutput(
        desktopBackdropSrgbColor, displayOutput.activeOutputMode, displayOutput.sdrPaperWhiteNits);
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
                      SDL_GPUTexture* screen, std::uint32_t width, std::uint32_t height, DesktopScene& scene) {
    if (!ensureSceneRenderResources(graphicsDevice, scene)) {
        return false;
    }
    const auto& frame = *scene.prepared;
    const bool drawPlanetGlobe = frame.surfaceMap != nullptr;
    if (drawPlanetGlobe && frame.surface.active && !frame.surface.mapOverlayOpen) {
        return drawDesktopSurfaceScene(graphicsDevice, commands, screen, width, height, scene);
    }

    const auto& effectiveView = frame.view;
    const auto cameraState = engine::planetView::toCameraState(effectiveView);
    const auto overlayMode = engine::planetView::toOverlayMode(effectiveView.layer);
    const auto vectorOverlayMode = effectiveView.vectorOverlay;
    const float meanTemperature =
        drawPlanetGlobe ? static_cast<float>(frame.surfaceMap->meanSurfaceTemperatureKelvin) : 0.0f;
    const auto marker = (drawPlanetGlobe && frame.surface.active) ? frame.surface.playerMarker : std::nullopt;

    const bool useOrbitalFilmicPostProcess =
        !drawPlanetGlobe || (!cameraState.orbitalFlatMapEnabled &&
                             overlayMode == engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface &&
                             !effectiveView.showGrid && vectorOverlayMode == engine::camera::VectorOverlayMode::None);
    SDL_GPUTexture* hdrSceneTarget = useOrbitalFilmicPostProcess
                                         ? scene.surfaceRenderer.filmicPostProcess().prepareSceneTarget(width, height)
                                         : nullptr;
    SDL_GPUGraphicsPipeline* hdrPipeline = hdrSceneTarget != nullptr
                                               ? render::world::acquireThermalGlobePipeline(
                                                     graphicsDevice, render::filmicPostProcess::hdrSceneTextureFormat)
                                               : nullptr;
    const bool drawWithFilmicPostProcess = hdrSceneTarget != nullptr && hdrPipeline != nullptr;
    SDL_GPUGraphicsPipeline* activePipeline =
        drawWithFilmicPostProcess
            ? hdrPipeline
            : render::world::acquireThermalGlobePipeline(graphicsDevice, graphicsDevice.swapchainFormat());
    if (activePipeline == nullptr) {
        return false;
    }
    SDL_GPUTexture* activeTarget = drawWithFilmicPostProcess ? hdrSceneTarget : screen;
    const render::device::SwapchainColorSpaceConfiguration activeThermalGlobeDisplayOutput =
        drawWithFilmicPostProcess ? render::device::SwapchainColorSpaceConfiguration{}
                                  : graphicsDevice.swapchainColorSpaceConfiguration();

    if (drawPlanetGlobe) {
        if (!render::world::drawThermalGlobe(
                commands, activeTarget, activePipeline, scene.skyTextures, scene.globeBuffers, cameraState,
                static_cast<float>(frame.aspectRatio), meanTemperature,
                render::world::referenceSilicateThermalEmissivity, frame.spaceSky, marker, frame.surfaceMap.get(),
                overlayMode, effectiveView.showGrid, vectorOverlayMode, false, frame.viewport,
                drawWithFilmicPostProcess, effectiveView.showContours, activeThermalGlobeDisplayOutput)) {
            return false;
        }
        if (!drawWithFilmicPostProcess) {
            return true;
        }
        const std::uint64_t filmicStartNanoseconds = engine::frameProfiler::readProfilerClockNanoseconds();
        const bool resolved = scene.surfaceRenderer.filmicPostProcess().applyAndResolve(
            commands, screen, graphicsDevice.swapchainFormat(), frame.viewport);
        const std::uint64_t filmicEndNanoseconds = engine::frameProfiler::readProfilerClockNanoseconds();
        if (resolved && filmicEndNanoseconds > filmicStartNanoseconds) {
            DERIVEAN_PROFILE_GPU_ZONE("GpuFilmicPostProcess",
                                      static_cast<double>(filmicEndNanoseconds - filmicStartNanoseconds) *
                                          engine::frameProfiler::millisecondsPerNanosecond);
        }
        return resolved;
    }

    // Welcome/setup screen: render full Space Sky (stars, Milky Way, Sun, analytical corona, Moon) behind HUD.
    const float fullAspect = height > 0U ? (static_cast<float>(width) / static_cast<float>(height)) : 1.6f;
    if (!render::world::drawThermalGlobe(
            commands, activeTarget, activePipeline, scene.skyTextures, scene.globeBuffers, cameraState, fullAspect,
            0.0f, render::world::referenceSilicateThermalEmissivity, frame.spaceSky, std::nullopt, nullptr,
            engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface, false,
            engine::camera::VectorOverlayMode::None, false, std::nullopt, drawWithFilmicPostProcess, false,
            activeThermalGlobeDisplayOutput)) {
        return false;
    }
    return !drawWithFilmicPostProcess || scene.surfaceRenderer.filmicPostProcess().applyAndResolve(
                                             commands, screen, graphicsDevice.swapchainFormat());
}

} // namespace

DesktopFrameResult drawDesktop(render::device::GraphicsDevice& graphicsDevice, ui::DiagnosticHud& desktop,
                               PresentedFrame* capture, DesktopScene* scene) {
    engine::frameProfiler::ScopedProfilerFrame profilerFrame{false};
    DesktopFrameResult result = DesktopFrameResult::Failed;
    {
        DERIVEAN_PROFILE_SCOPE("DesktopFrameTotal");
        const auto frameStarted = std::chrono::steady_clock::now();
        SDL_GPUDevice* device = graphicsDevice.deviceHandle();
        SDL_Window* window = graphicsDevice.windowHandle();
        if (!device) {
            return DesktopFrameResult::Failed;
        }
        const render::device::SwapchainColorSpaceConfiguration activeDisplayOutput =
            graphicsDevice.swapchainColorSpaceConfiguration();
        const ScopedDesktopClearDisplayOutput clearDisplayOutputScope(activeDisplayOutput);
        if (window) {
            const auto viewport = input::readDesktopViewport(window);
            if (!viewport) {
                return DesktopFrameResult::Retry;
            }
            desktop.resizeViewport(viewport->pixelWidth, viewport->pixelHeight,
                                   input::computeWindowPixelDensity(*viewport));
        }
        {
            DERIVEAN_PROFILE_SCOPE("ScenePreparation");
            if (scene && !prepareScene(*scene, desktop, window != nullptr)) {
                return DesktopFrameResult::Failed;
            }
        }
        const bool trackPerformanceOverlay = desktop.performanceOverlayVisible();
        const double prepareMilliseconds =
            trackPerformanceOverlay
                ? std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - frameStarted).count()
                : 0.0;
        if (capture == nullptr && window != nullptr) {
            result = detail::drawDesktopDirectSwapchain(
                graphicsDevice, desktop, device, window, scene, prepareMilliseconds,
                [](render::device::GraphicsDevice& activeGraphics, SDL_GPUCommandBuffer* activeCommands,
                   SDL_GPUTexture* activeTarget, std::uint32_t targetWidth, std::uint32_t targetHeight,
                   DesktopScene& activeScene) {
                    return drawOrbitalScene(activeGraphics, activeCommands, activeTarget, targetWidth, targetHeight,
                                            activeScene);
                },
                clearTarget);
        } else {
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
            graphicsDevice.beginFrameUploadEpoch();

            const auto encodeStarted =
                trackPerformanceOverlay ? std::chrono::steady_clock::now() : std::chrono::steady_clock::time_point{};
            bool backgroundDrawn = false;
            {
                DERIVEAN_PROFILE_SCOPE("VisibilityAndTerrainRender");
                backgroundDrawn = (scene && visible)
                                      ? drawOrbitalScene(graphicsDevice, commands, screen, width, height, *scene)
                                      : clearTarget(commands, screen);
            }
            const auto overlayAndSubmitStarted = detail::recordDesktopPerformanceBeforeOverlay(
                desktop, scene, width, height, prepareMilliseconds, encodeStarted, backgroundDrawn);
            bool drawn = false;
            {
                DERIVEAN_PROFILE_SCOPE("HudAndRmlUi");
                drawn = backgroundDrawn && desktop.renderOverlay(commands, screen);
            }

            using Presentation = PresentedFrame::Presentation;
            FrameIdentity identity{desktop.inspectorVisible()};
            identity.paperWhiteLuminanceNits = graphicsDevice.sdrPaperWhiteNits();
            auto presentation = Presentation::unavailable;
            bool submitted = false;
            SDL_GPUFence* submissionCompletionFence = nullptr;
            std::optional<std::chrono::steady_clock::time_point> commandBufferSubmittedTimestamp{};
            const auto submit = [&](bool accepted) {
                DERIVEAN_PROFILE_SCOPE("SwapchainPresent");
                if (accepted && drawn) {
                    presentation = frame.present(commands, window);
                }
                commandBufferSubmittedTimestamp = std::chrono::steady_clock::now();
                submissionCompletionFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commands);
                submitted = (submissionCompletionFence != nullptr);
                return submitted && presentation == Presentation::complete;
            };

            if (scene) {
                identity.frameNumber = scene->planet.publish(scene->prepared, visible, submit);
                scene->globeBuffers.finishSubmission(submitted);
                scene->surfaceRenderer.finishSubmission(submitted);
                scene->planet.updateLocalSignedDistanceCollisionField(scene->surfaceRenderer.latestCollisionField());
            } else {
                submit(true);
            }
            const auto frameSubmitted = std::chrono::steady_clock::now();
            desktop.finishFrameSubmission(submitted);
            graphicsDevice.finishFrameUploadSubmission(submitted, submissionCompletionFence);
            detail::recordDesktopPerformanceAfterSubmission(desktop, overlayAndSubmitStarted, submitted && drawn);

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
                identity.frameMilliseconds =
                    std::chrono::duration<double, std::milli>(frameSubmitted - frameStarted).count();
            }
            identity.commandBufferSubmittedTimestamp = commandBufferSubmittedTimestamp;
            if (auto previousIdentity = frame.publish(std::move(identity)); previousIdentity && scene) {
                scene->planet.retireOffMainThread(std::move(previousIdentity->planet));
            }
            result = DesktopFrameResult::Complete;
        }
    }
    if (result == DesktopFrameResult::Complete) {
        profilerFrame.commit();
        if (scene != nullptr && !engine::frameProfiler::isProfilerFrameActive()) {
            scene->planet.updateFrameProfilerSnapshot(engine::frameProfiler::latestFrameProfilerSnapshot());
        }
    }
    return result;
}

} // namespace derivean::application
