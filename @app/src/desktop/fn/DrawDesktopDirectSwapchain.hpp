#pragma once

#include "desktop/fn/DrawDesktop.hpp"
#include "desktop/fn/RecordDesktopPerformanceOverlay.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "frame-profiler/service/ScopedFrameProfilerZone.hpp"

#include <chrono>

namespace derivean::application::detail {

template <typename DrawBackgroundFn, typename ClearTargetFn>
[[nodiscard]] inline DesktopFrameResult drawDesktopDirectSwapchain(render::device::GraphicsDevice& graphicsDevice,
                                                                   ui::DiagnosticHud& desktop, SDL_GPUDevice* device,
                                                                   SDL_Window* window, DesktopScene* scene,
                                                                   double prepareMilliseconds,
                                                                   DrawBackgroundFn&& drawBackground,
                                                                   ClearTargetFn&& clearScreen) {
    const std::uint32_t width = desktop.widthPixels();
    const std::uint32_t height = desktop.heightPixels();
    const bool visible = scene && !desktop.setupVisible();
    SDL_GPUCommandBuffer* commands = SDL_AcquireGPUCommandBuffer(device);
    if (!commands) {
        return DesktopFrameResult::Failed;
    }
    graphicsDevice.beginFrameUploadEpoch();
    SDL_GPUTexture* swapchainTexture = nullptr;
    std::uint32_t swapchainWidth = 0U;
    std::uint32_t swapchainHeight = 0U;
    if (!SDL_WaitAndAcquireGPUSwapchainTexture(commands, window, &swapchainTexture, &swapchainWidth,
                                               &swapchainHeight)) {
        SDL_CancelGPUCommandBuffer(commands);
        graphicsDevice.finishFrameUploadSubmission(false);
        return DesktopFrameResult::Failed;
    }
    if (!swapchainTexture || swapchainWidth != width || swapchainHeight != height) {
        SDL_GPUFence* const retryCompletionFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commands);
        const bool submitted = (retryCompletionFence != nullptr);
        graphicsDevice.finishFrameUploadSubmission(submitted, retryCompletionFence);
        if (swapchainTexture && scene) {
            scene->planet.invalidatePresentation();
        }
        return submitted ? DesktopFrameResult::Retry : DesktopFrameResult::Failed;
    }
    const bool trackPerformanceOverlay = desktop.performanceOverlayVisible();
    const auto encodeStarted =
        trackPerformanceOverlay ? std::chrono::steady_clock::now() : std::chrono::steady_clock::time_point{};
    bool backgroundDrawn = false;
    {
        DERIVEAN_PROFILE_SCOPE("VisibilityAndTerrainRender");
        backgroundDrawn = (scene && visible)
                              ? drawBackground(graphicsDevice, commands, swapchainTexture, width, height, *scene)
                              : clearScreen(commands, swapchainTexture);
    }
    const auto overlayAndSubmitStarted = recordDesktopPerformanceBeforeOverlay(
        desktop, scene, width, height, prepareMilliseconds, encodeStarted, backgroundDrawn);
    bool drawn = false;
    {
        DERIVEAN_PROFILE_SCOPE("HudAndRmlUi");
        drawn = backgroundDrawn && desktop.renderOverlay(commands, swapchainTexture);
    }
    bool submitted = false;
    SDL_GPUFence* submissionCompletionFence = nullptr;
    const auto submitDirect = [&](bool accepted) {
        DERIVEAN_PROFILE_SCOPE("SwapchainPresent");
        submissionCompletionFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commands);
        submitted = (submissionCompletionFence != nullptr);
        return submitted && accepted && drawn;
    };
    bool published = false;
    if (scene) {
        published = scene->planet.publish(scene->prepared, visible, submitDirect).has_value();
        scene->globeBuffers.finishSubmission(submitted);
        scene->surfaceRenderer.finishSubmission(submitted);
        scene->planet.updateLocalSignedDistanceCollisionField(scene->surfaceRenderer.latestCollisionField());
        const auto activeThrottleState = scene->framePacingTelemetry.throttleState;
        const bool quietThrottledForGovernor =
            desktop.hasBlockingModalOpen() || activeThrottleState == render::device::QuietThrottleState::ModalQuiet ||
            activeThrottleState == render::device::QuietThrottleState::UnfocusedQuiet ||
            activeThrottleState == render::device::QuietThrottleState::MinimizedSuspended;
        const bool activeSurfaceFrame = submitted && visible && !quietThrottledForGovernor &&
                                        scene->prepared != nullptr && scene->prepared->surface.active &&
                                        !scene->prepared->surface.mapOverlayOpen;
        if (activeSurfaceFrame) {
            const auto submissionClock = std::chrono::steady_clock::now();
            if (scene->hasLastSurfaceSubmissionClock) {
                const double frameIntervalMilliseconds =
                    std::chrono::duration<double, std::milli>(submissionClock - scene->lastSurfaceSubmissionClock)
                        .count();
                scene->surfaceRenderer.recordObservedGpuFrameMilliseconds(frameIntervalMilliseconds);
            }
            scene->lastSurfaceSubmissionClock = submissionClock;
            scene->hasLastSurfaceSubmissionClock = true;
        } else {
            scene->hasLastSurfaceSubmissionClock = false;
        }
    } else {
        published = submitDirect(true);
    }
    desktop.finishFrameSubmission(submitted);
    graphicsDevice.finishFrameUploadSubmission(submitted, submissionCompletionFence);
    recordDesktopPerformanceAfterSubmission(desktop, overlayAndSubmitStarted, submitted && drawn);
    if (!submitted || !drawn) {
        return DesktopFrameResult::Failed;
    }
    return published ? DesktopFrameResult::Complete : DesktopFrameResult::Retry;
}

} // namespace derivean::application::detail
