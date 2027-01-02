// Cohesive CatalogApplication interactive event loop (263 lines): handles SDL window/input events, viewport
// resize, keyboard shortcuts, and sidebar UI action dispatch for turntable and macro-landscape specimens.
#include "application/service/CatalogApplication.hpp"

#include "device/fn/WindowViewportMetrics.hpp"
#include "specimen/constant/CatalogSpecimenTable.hpp"
#include "turntable/fn/CatalogCameraMath.hpp"

#include <algorithm>
#include <cstdio>
#include <memory>

namespace derivean::catalog {

void CatalogApplication::releasePointerCaptureState() noexcept {
    if (sidebarCapturedButton_ == SDL_BUTTON_LEFT) {
        userInterface_.processMouseButton(0, false);
    }
    sidebarCapturedButton_ = 0U;
    activeDragMode_ = DragMode::None;
    activeDragButton_ = 0U;
}

void CatalogApplication::toggleClayGeometryMode() {
    lightingState_.clayGeometryMode = !lightingState_.clayGeometryMode;
    userInterface_.synchronizeControls(activeSpecimen_, lightingState_, referenceGridEnabled_);
    showToast(lightingState_.clayGeometryMode ? "Clay mode: On" : "Clay mode: Off", 2.0);
}

void CatalogApplication::toggleReferenceGrid() {
    referenceGridEnabled_ = !referenceGridEnabled_;
    userInterface_.synchronizeControls(activeSpecimen_, lightingState_, referenceGridEnabled_);
    showToast(referenceGridEnabled_ ? "Scale grid: On" : "Scale grid: Off", 2.0);
}

void CatalogApplication::toggleSidebarVisibility() {
    const bool nextSidebarVisible = !userInterface_.sidebarVisible();
    if (!nextSidebarVisible && sidebarCapturedButton_ != 0U) {
        if (sidebarCapturedButton_ == SDL_BUTTON_LEFT) {
            userInterface_.processMouseButton(0, false);
        }
        sidebarCapturedButton_ = 0U;
    }
    userInterface_.setSidebarVisible(nextSidebarVisible);
}

void CatalogApplication::handleInteractiveEvent(const SDL_Event& event, SDL_Window* window, bool hideUserInterface,
                                                bool& runningInOut) {
    if (event.type == SDL_EVENT_QUIT || event.type == SDL_EVENT_WINDOW_CLOSE_REQUESTED) {
        runningInOut = false;
        return;
    }
    if (event.type == SDL_EVENT_WINDOW_FOCUS_LOST || event.type == SDL_EVENT_WINDOW_MOUSE_LEAVE) {
        releasePointerCaptureState();
        return;
    }
    if (event.type == SDL_EVENT_WINDOW_PIXEL_SIZE_CHANGED || event.type == SDL_EVENT_WINDOW_RESIZED ||
        event.type == SDL_EVENT_WINDOW_DISPLAY_SCALE_CHANGED) {
        if (const auto viewport = render::device::readWindowViewport(window); viewport && !hideUserInterface) {
            userInterface_.resizeViewport(viewport->pixelWidth, viewport->pixelHeight,
                                          render::device::computeWindowPixelDensity(*viewport));
        }
        return;
    }
    if (event.type == SDL_EVENT_KEY_DOWN && !event.key.repeat) {
        const bool noCommandModifiers = (event.key.mod & (SDL_KMOD_GUI | SDL_KMOD_ALT | SDL_KMOD_CTRL)) == 0U;
        if (event.key.key == SDLK_ESCAPE) {
            runningInOut = false;
        } else if (event.key.key == SDLK_B && noCommandModifiers && !hideUserInterface) {
            toggleSidebarVisibility();
        } else if (event.key.key == SDLK_F && noCommandModifiers) {
            cameraState_ = frameCameraForSpecimen(lookupCatalogSpecimen(activeSpecimen_));
        } else if (event.key.key == SDLK_C && noCommandModifiers) {
            toggleClayGeometryMode();
        } else if (event.key.key == SDLK_G && noCommandModifiers) {
            toggleReferenceGrid();
        } else if (event.key.key == SDLK_LEFTBRACKET || event.key.key == SDLK_RIGHTBRACKET) {
            const auto currentIndex = static_cast<std::uint32_t>(activeSpecimen_);
            const std::uint32_t nextIndex = event.key.key == SDLK_RIGHTBRACKET
                                                ? ((currentIndex + 1U) % catalogSpecimenCount)
                                                : ((currentIndex + catalogSpecimenCount - 1U) % catalogSpecimenCount);
            selectSpecimen(static_cast<CatalogSpecimenKind>(nextIndex));
        }
        return;
    }
    if (event.type == SDL_EVENT_MOUSE_MOTION) {
        const float logicalX = event.motion.x;
        const float logicalY = event.motion.y;
        const float deltaLogicalX = logicalX - lastPointerLogicalX_;
        const float deltaLogicalY = logicalY - lastPointerLogicalY_;
        lastPointerLogicalX_ = logicalX;
        lastPointerLogicalY_ = logicalY;
        if (activeDragMode_ != DragMode::None) {
            const float pixelDensity = std::max(SDL_GetWindowPixelDensity(window), 1.0f);
            const float deltaHorizontalPixels = deltaLogicalX * pixelDensity;
            const float deltaVerticalPixels = deltaLogicalY * pixelDensity;
            float stageHeightPixels = 900.0f;
            if (!hideUserInterface) {
                const SDL_Rect stageRectangle = userInterface_.computeTurntableViewportPixels(false);
                stageHeightPixels = static_cast<float>(std::max(stageRectangle.h, 1));
            } else {
                int windowWidthPixels = 0;
                int windowHeightPixels = 0;
                if (SDL_GetWindowSizeInPixels(window, &windowWidthPixels, &windowHeightPixels) &&
                    windowHeightPixels > 0) {
                    stageHeightPixels = static_cast<float>(windowHeightPixels);
                }
            }
            if (activeDragMode_ == DragMode::Orbit) {
                orbitCatalogCamera(cameraState_, deltaHorizontalPixels, deltaVerticalPixels, stageHeightPixels);
            } else {
                panCatalogCamera(cameraState_, deltaHorizontalPixels, deltaVerticalPixels, stageHeightPixels);
            }
        } else if (!hideUserInterface && userInterface_.sidebarVisible()) {
            userInterface_.processPointerMotion(logicalX, logicalY);
        }
        return;
    }
    if (event.type == SDL_EVENT_MOUSE_BUTTON_DOWN) {
        lastPointerLogicalX_ = event.button.x;
        lastPointerLogicalY_ = event.button.y;
        if (activeDragMode_ != DragMode::None) {
            return;
        }
        if (!hideUserInterface && userInterface_.isPointInsideSidebar(event.button.x)) {
            userInterface_.processPointerMotion(event.button.x, event.button.y);
            if (sidebarCapturedButton_ == 0U && event.button.button == SDL_BUTTON_LEFT) {
                sidebarCapturedButton_ = event.button.button;
                userInterface_.processMouseButton(0, true);
            }
        } else if (sidebarCapturedButton_ == 0U) {
            if (event.button.button == SDL_BUTTON_LEFT) {
                activeDragMode_ = DragMode::Orbit;
                activeDragButton_ = event.button.button;
            } else if (event.button.button == SDL_BUTTON_RIGHT || event.button.button == SDL_BUTTON_MIDDLE) {
                activeDragMode_ = DragMode::Pan;
                activeDragButton_ = event.button.button;
            }
        }
        return;
    }
    if (event.type == SDL_EVENT_MOUSE_BUTTON_UP) {
        if (sidebarCapturedButton_ != 0U && event.button.button == sidebarCapturedButton_) {
            userInterface_.processPointerMotion(event.button.x, event.button.y);
            if (event.button.button == SDL_BUTTON_LEFT) {
                userInterface_.processMouseButton(0, false);
            }
            sidebarCapturedButton_ = 0U;
        }
        if (activeDragMode_ != DragMode::None && event.button.button == activeDragButton_) {
            activeDragMode_ = DragMode::None;
            activeDragButton_ = 0U;
        }
        return;
    }
    if (event.type == SDL_EVENT_MOUSE_WHEEL) {
        const float amount = event.wheel.direction == SDL_MOUSEWHEEL_FLIPPED ? -event.wheel.y : event.wheel.y;
        if (!hideUserInterface && activeDragMode_ == DragMode::None &&
            userInterface_.isPointInsideSidebar(event.wheel.mouse_x)) {
            userInterface_.processMouseWheel(amount);
        } else {
            zoomCatalogCamera(cameraState_, amount);
        }
    }
}

int CatalogApplication::runInteractive(const CatalogRuntimeOptions& options) {
    SDL_SetHint(SDL_HINT_MOUSE_FOCUS_CLICKTHROUGH, "1");
    if (!SDL_Init(SDL_INIT_VIDEO)) {
        std::fprintf(stderr, "[catalog] SDL_Init failed: %s\n", SDL_GetError());
        return 1;
    }
    const std::unique_ptr<SDL_Window, decltype(&SDL_DestroyWindow)> window(
        SDL_CreateWindow("DeRivean — Archetype & Material Catalog", static_cast<int>(options.viewportWidthPixels),
                         static_cast<int>(options.viewportHeightPixels),
                         SDL_WINDOW_RESIZABLE | SDL_WINDOW_HIGH_PIXEL_DENSITY),
        SDL_DestroyWindow);
    if (!window || !SDL_SetWindowMinimumSize(window.get(), 820, 560)) {
        std::fprintf(stderr, "[catalog] Window creation failed: %s\n", SDL_GetError());
        return 1;
    }

    lightingState_.clayGeometryMode = options.clayGeometryMode;
    referenceGridEnabled_ = options.referenceGridEnabledOverride.value_or(true);
    if (options.singleSpecimenIdentifier) {
        const auto requested = findCatalogSpecimenByIdentifier(*options.singleSpecimenIdentifier);
        if (!requested) {
            std::fprintf(stderr, "[catalog] Unknown --specimen identifier: %s\n",
                         options.singleSpecimenIdentifier->c_str());
            return 1;
        }
        selectSpecimen(*requested);
    }
    applyRuntimeCameraAndLightingOverrides(options);

    const auto viewport = render::device::readWindowViewport(window.get());
    if (!viewport || !initializeGraphicsAndSubsystems(window.get(), viewport->pixelWidth, viewport->pixelHeight,
                                                      render::device::computeWindowPixelDensity(*viewport), options)) {
        return 1;
    }
    SDL_RaiseWindow(window.get());
    std::fprintf(stdout, "[catalog] Ready in %.1f ms (zero-planet turntable).\n", startupMilliseconds_);

    bool running = true;
    auto lastTelemetryUpdate = std::chrono::steady_clock::now();
    auto lastFrameClock = lastTelemetryUpdate;

    constexpr SDL_WindowFlags concealedWindowFlags = SDL_WINDOW_MINIMIZED | SDL_WINDOW_HIDDEN;
    while (running) {
        SDL_Event event{};
        while (SDL_PollEvent(&event)) {
            handleInteractiveEvent(event, window.get(), options.hideUserInterface, running);
        }
        updateToastExpiry();
        if (!running) {
            break;
        }
        if ((SDL_GetWindowFlags(window.get()) & concealedWindowFlags) != 0U) {
            SDL_WaitEventTimeout(nullptr, 16);
            lastFrameClock = std::chrono::steady_clock::now();
            continue;
        }
        const auto frameStart = std::chrono::steady_clock::now();
        const float deltaSeconds =
            std::clamp(std::chrono::duration<float>(frameStart - lastFrameClock).count(), 0.0f, 0.05f);
        lastFrameClock = frameStart;
        if (lookupCatalogSpecimen(activeSpecimen_).isMacroLandscape) {
            const bool* keyboardState = SDL_GetKeyboardState(nullptr);
            if (keyboardState != nullptr) {
                const float forwardInput =
                    (keyboardState[SDL_SCANCODE_W] ? 1.0f : 0.0f) - (keyboardState[SDL_SCANCODE_S] ? 1.0f : 0.0f);
                const float rightInput =
                    (keyboardState[SDL_SCANCODE_D] ? 1.0f : 0.0f) - (keyboardState[SDL_SCANCODE_A] ? 1.0f : 0.0f);
                const float verticalInput =
                    (keyboardState[SDL_SCANCODE_E] ? 1.0f : 0.0f) - (keyboardState[SDL_SCANCODE_Q] ? 1.0f : 0.0f);
                const float speedMultiplier =
                    (keyboardState[SDL_SCANCODE_LSHIFT] || keyboardState[SDL_SCANCODE_RSHIFT]) ? 3.0f : 1.0f;
                flyCatalogCamera(cameraState_, forwardInput, rightInput, verticalInput, speedMultiplier, deltaSeconds);
            }
        }
        if (!renderToSwapchain(window.get(), options.hideUserInterface)) {
            std::fprintf(stderr, "[catalog] Swapchain render failed: %s\n", SDL_GetError());
            shutdownSubsystems();
            return 1;
        }
        const double elapsedMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - frameStart).count();
        smoothedFrameMilliseconds_ = smoothedFrameMilliseconds_ * 0.90 + std::max(elapsedMilliseconds, 0.1) * 0.10;
        smoothedFramesPerSecond_ = 1000.0 / std::max(smoothedFrameMilliseconds_, 0.1);

        const auto nowClock = std::chrono::steady_clock::now();
        if (!options.hideUserInterface &&
            std::chrono::duration<double, std::milli>(nowClock - lastTelemetryUpdate).count() >= 200.0) {
            userInterface_.updateTelemetry(smoothedFramesPerSecond_, smoothedFrameMilliseconds_, startupMilliseconds_);
            lastTelemetryUpdate = nowClock;
        }
    }

    shutdownSubsystems();
    return 0;
}

} // namespace derivean::catalog
