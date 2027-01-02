#include "application/service/SandboxApplication.hpp"

#include "device/fn/WindowViewportMetrics.hpp"
#include "surface-explorer/fn/SurfaceExplorerSmoothing.hpp"

#include <algorithm>
#include <cstdio>
#include <memory>

namespace derivean::sandbox {

int SandboxApplication::runInteractive(const SandboxRuntimeOptions& options) {
    if (options.enableMcp) {
        installTerminationSignalHandlers();
        if (!mcpServer_.open()) {
            std::fprintf(stderr, "[sandbox] Could not open local MCP socket.\n");
            return 1;
        }
    }
    SDL_SetHint(SDL_HINT_MOUSE_FOCUS_CLICKTHROUGH, "1");
    if (!SDL_Init(SDL_INIT_VIDEO)) {
        std::fprintf(stderr, "[sandbox] SDL_Init failed: %s\n", SDL_GetError());
        return 1;
    }
    const std::unique_ptr<SDL_Window, decltype(&SDL_DestroyWindow)> window(
        SDL_CreateWindow("DeRivean — 3D Sandbox", static_cast<int>(options.viewportWidthPixels),
                         static_cast<int>(options.viewportHeightPixels),
                         SDL_WINDOW_RESIZABLE | SDL_WINDOW_HIGH_PIXEL_DENSITY),
        SDL_DestroyWindow);
    if (!window || !SDL_SetWindowMinimumSize(window.get(), 800, 540)) {
        std::fprintf(stderr, "[sandbox] Window creation failed: %s\n", SDL_GetError());
        return 1;
    }

    activeWindow_ = window.get();
    const auto viewport = render::device::readWindowViewport(window.get());
    if (!viewport || !initializeGraphicsAndSubsystems(window.get(), viewport->pixelWidth, viewport->pixelHeight,
                                                      render::device::computeWindowPixelDensity(*viewport),
                                                      options.hideUserInterface)) {
        activeWindow_ = nullptr;
        return 1;
    }

    SDL_RaiseWindow(window.get());
    std::fprintf(stdout, "[sandbox] Ready in %.1f ms on scene '%s'.\n", startupMilliseconds_,
                 std::string(world_.activeSceneDescriptor().identifier).c_str());

    const SandboxMcpTools mcpTools = buildMcpTools(false);
    bool running = true;
    auto lastStepClock = std::chrono::steady_clock::now();
    auto lastTelemetryClock = lastStepClock;

    constexpr SDL_WindowFlags concealedWindowFlags = SDL_WINDOW_MINIMIZED | SDL_WINDOW_HIDDEN;
    while (running && !isTerminationSignalRequested()) {
        SDL_Event event{};
        while (SDL_PollEvent(&event)) {
            handleInteractiveEvent(event, window.get(), options.hideUserInterface, running);
        }
        if (options.enableMcp) {
            mcpServer_.poll(mcpTools);
        }
        updateToastExpiry();
        if (!running || isTerminationSignalRequested()) {
            break;
        }
        if ((SDL_GetWindowFlags(window.get()) & concealedWindowFlags) != 0U) {
            SDL_WaitEventTimeout(nullptr, 16);
            lastStepClock = std::chrono::steady_clock::now();
            continue;
        }

        const auto nowClock = std::chrono::steady_clock::now();
        const double deltaSeconds =
            std::clamp(std::chrono::duration<double>(nowClock - lastStepClock).count(), 0.0, 0.05);
        lastStepClock = nowClock;

        const auto motion = buildActiveSurfaceMotion();
        pendingSurfaceJump_ = false;
        const auto& explorer = world_.explorer();
        const bool shouldMove = motion.forward != 0.0 || motion.lateral != 0.0 ||
                                (explorer.flying && motion.vertical != 0.0) || motion.jump ||
                                (!explorer.flying && (!explorer.grounded || explorer.altitudeMeters > 0.0 ||
                                                      explorer.radialVelocityMetersPerSecond != 0.0)) ||
                                engine::surfaceExplorer::hasActiveSurfaceExplorerTransition(explorer);
        if (shouldMove) {
            reportWorldOutcome(world_.stepMotion(motion, deltaSeconds));
        }
        world_.stepLiveTime(deltaSeconds);

        const auto frameStart = std::chrono::steady_clock::now();
        if (!renderToSwapchain(window.get(), options.hideUserInterface)) {
            std::fprintf(stderr, "[sandbox] Swapchain render failed: %s\n", SDL_GetError());
            releasePointerLock(window.get());
            activeWindow_ = nullptr;
            shutdownGraphicsAndSubsystems();
            return 1;
        }
        const double frameMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - frameStart).count();
        smoothedFrameMilliseconds_ = smoothedFrameMilliseconds_ * 0.90 + std::max(frameMilliseconds, 0.1) * 0.10;
        smoothedFramesPerSecond_ = 1000.0 / std::max(smoothedFrameMilliseconds_, 0.1);

        if (userInterfaceInitialized_ &&
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - lastTelemetryClock).count() >=
                200.0) {
            synchronizeInterface();
            userInterface_.updatePerformanceMetrics(smoothedFramesPerSecond_, smoothedFrameMilliseconds_,
                                                    world_.renderStatistics());
            lastTelemetryClock = std::chrono::steady_clock::now();
        }
    }

    releasePointerLock(window.get());
    activeWindow_ = nullptr;
    shutdownGraphicsAndSubsystems();
    return 0;
}

} // namespace derivean::sandbox
