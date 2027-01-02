// Cohesive SandboxApplication lifecycle and subsystem orchestration (281 lines): owns signal registration,
// GPU/window/UI/renderer initialization, top-level run dispatch, and deterministic teardown.
#include "application/service/SandboxApplication.hpp"

#include <atomic>
#include <csignal>
#include <cstdio>
#include <nlohmann/json.hpp>
#include <utility>

namespace derivean::sandbox {
namespace {

std::atomic_bool sandboxStopRequested = false;
static_assert(std::atomic_bool::is_always_lock_free);

void handleTerminationSignal(int) {
    sandboxStopRequested.store(true, std::memory_order_relaxed);
}

void installSignalHandlers() noexcept {
    std::signal(SIGINT, handleTerminationSignal);
    std::signal(SIGTERM, handleTerminationSignal);
#ifdef _WIN32
    std::signal(SIGBREAK, handleTerminationSignal);
#endif
}

} // namespace

SandboxApplication::SandboxApplication(std::chrono::steady_clock::time_point processStartClock) noexcept
    : processStartClock_(processStartClock) {
}

SandboxApplication::~SandboxApplication() {
    shutdownGraphicsAndSubsystems();
    std::error_code filesystemError;
    for (const auto& filePath : archivedMcpScreenshots_) {
        std::filesystem::remove(filePath, filesystemError);
    }
    archivedMcpScreenshots_.clear();
}

int SandboxApplication::run(const SandboxRuntimeOptions& options) {
    activeOptions_ = options;
    sandboxStopRequested.store(false, std::memory_order_relaxed);

    if (auto initialized = world_.initialize(options); !initialized) {
        std::fprintf(stderr, "[sandbox] Failed to initialize Sandbox world: %s\n", initialized.error().c_str());
        return 1;
    }
    startupMilliseconds_ =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - processStartClock_).count();

    if (options.headless) {
        return runHeadlessMcp(options);
    }
    return runInteractive(options);
}

void SandboxApplication::installTerminationSignalHandlers() noexcept {
    installSignalHandlers();
}

bool SandboxApplication::isTerminationSignalRequested() noexcept {
    return sandboxStopRequested.load(std::memory_order_relaxed);
}

void SandboxApplication::resolveActiveTargetPixelDimensions(std::uint32_t& widthPixelsOut,
                                                            std::uint32_t& heightPixelsOut) const noexcept {
    if (activeWindow_ != nullptr) {
        int windowWidthPixels = 0;
        int windowHeightPixels = 0;
        if (SDL_GetWindowSizeInPixels(activeWindow_, &windowWidthPixels, &windowHeightPixels) &&
            windowWidthPixels > 0 && windowHeightPixels > 0) {
            widthPixelsOut = static_cast<std::uint32_t>(windowWidthPixels);
            heightPixelsOut = static_cast<std::uint32_t>(windowHeightPixels);
            return;
        }
    }
    if (userInterfaceInitialized_) {
        widthPixelsOut = std::max(userInterface_.viewportWidthPixels(), 1U);
        heightPixelsOut = std::max(userInterface_.viewportHeightPixels(), 1U);
        return;
    }
    widthPixelsOut = std::max(activeOptions_.viewportWidthPixels, 1U);
    heightPixelsOut = std::max(activeOptions_.viewportHeightPixels, 1U);
}

bool SandboxApplication::initializeUserInterface(std::uint32_t viewportWidthPixels, std::uint32_t viewportHeightPixels,
                                                 float displayDensityScale) {
    if (userInterfaceInitialized_) {
        return true;
    }
    SandboxInterfaceCallbacks callbacks{};
    callbacks.onSelectScene = [this](std::size_t sceneIndex) {
        if (auto outcome = world_.selectScene(sceneIndex); !outcome) {
            showToast(outcome.error(), true);
        } else {
            surfaceInspectorVisible_ = false;
            surfaceInspectionReport_.reset();
            ++surfaceInspectionReportRevision_;
            synchronizeInterface();
            showToast("Teleported to " + std::string(world_.activeSceneDescriptor().displayName));
        }
    };
    callbacks.onSelectLightingPreset = [this](SandboxLightingPreset preset) {
        if (auto outcome = world_.setLightingPreset(preset); !outcome) {
            showToast(outcome.error(), true);
        } else {
            synchronizeInterface();
        }
    };
    callbacks.onSelectWeatherPreset = [this](SandboxWeatherPreset preset) {
        if (auto outcome = world_.setWeatherPreset(preset); !outcome) {
            showToast(outcome.error(), true);
        } else {
            synchronizeInterface();
            showToast("Weather: " + std::string(sandboxWeatherPresetLabel(preset)));
        }
    };
    callbacks.onAdvanceSolarHour = [this]() {
        reportWorldOutcome(world_.advanceSolarTimeSeconds(3600.0));
        synchronizeInterface();
    };
    callbacks.onToggleLiveTime = [this]() {
        reportWorldOutcome(world_.toggleLiveTime());
        synchronizeInterface();
    };
    callbacks.onToggleFlight = [this]() {
        reportWorldOutcome(world_.toggleFlight());
        synchronizeInterface();
    };
    callbacks.onCycleFlashlight = [this]() {
        reportWorldOutcome(world_.cycleFlashlightMode());
        synchronizeInterface();
    };
    callbacks.onToggleClayGeometryMode = [this]() {
        reportWorldOutcome(world_.toggleClayGeometryMode());
        synchronizeInterface();
        showToast(world_.clayGeometryMode() ? "Clay mode: On" : "Clay mode: Off");
    };
    callbacks.onResetPose = [this]() {
        if (const auto outcome = world_.resetActiveScenePose(); !outcome) {
            showToast(outcome.error(), true);
        } else {
            synchronizeInterface();
            showToast("Reset camera pose for " + std::string(world_.activeSceneDescriptor().displayName));
        }
    };
    callbacks.onCaptureScreenshot = [this]() {
        triggerInteractiveScreenshot(activeOptions_.hideUserInterface);
    };
    callbacks.onCloseSurfaceInspector = [this]() {
        closeSurfaceInspector();
    };
    callbacks.onCopySurfaceInspector = [this]() {
        copySurfaceInspectionReport();
    };

    if (!userInterface_.initialize(graphicsDevice_, viewportWidthPixels, viewportHeightPixels, displayDensityScale,
                                   std::move(callbacks))) {
        std::fprintf(stderr, "[sandbox] RmlUi initialization failed.\n");
        return false;
    }
    userInterfaceInitialized_ = true;
    synchronizeInterface();
    return true;
}

bool SandboxApplication::initializeGraphicsAndSubsystems(SDL_Window* window, std::uint32_t viewportWidthPixels,
                                                         std::uint32_t viewportHeightPixels, float displayDensityScale,
                                                         bool hideUserInterface) {
    if (graphicsInitialized_) {
        return true;
    }
    if (!graphicsDevice_.initialize(window)) {
        std::fprintf(stderr, "[sandbox] GraphicsDevice initialization failed: %s\n", SDL_GetError());
        return false;
    }
    surfaceRenderer_.setSharedWorkQueue(world_.sharedWorkQueue());
    if (!skyTextures_.initialize(graphicsDevice_) || !surfaceRenderer_.initialize(graphicsDevice_)) {
        std::fprintf(stderr, "[sandbox] Surface renderer initialization failed: %s\n", SDL_GetError());
        shutdownGraphicsAndSubsystems();
        return false;
    }
    if (!hideUserInterface &&
        !initializeUserInterface(viewportWidthPixels, viewportHeightPixels, displayDensityScale)) {
        shutdownGraphicsAndSubsystems();
        return false;
    }

    graphicsInitialized_ = true;
    return true;
}

void SandboxApplication::shutdownGraphicsAndSubsystems() noexcept {
    offscreenTarget_.release();
    if (userInterfaceInitialized_) {
        userInterface_.shutdown();
        userInterfaceInitialized_ = false;
    }
    surfaceRenderer_.release();
    skyTextures_.release();
    graphicsDevice_.shutdown();
    graphicsInitialized_ = false;
}

SandboxMcpTools SandboxApplication::buildMcpTools(bool headlessMode) {
    return SandboxMcpTools{
        .world = world_,
        .headless = headlessMode,
        .isSidebarVisible =
            [this]() {
                return !activeOptions_.hideUserInterface && userInterface_.drawerVisible();
            },
        .setSidebarVisible =
            [this](bool visible) {
                userInterface_.setDrawerVisible(visible);
            },
        .captureScreenshot =
            [this](bool hideUserInterface) {
                return captureMcpScreenshot(hideUserInterface || activeOptions_.hideUserInterface);
            },
        .inspectSurfacePoint =
            [this](const nlohmann::json& arguments) {
                return handleInspectSurfacePointMcp(arguments);
            },
    };
}

int SandboxApplication::runHeadlessMcp(const SandboxRuntimeOptions& /*options*/) {
    installSignalHandlers();
    if (!mcpServer_.open()) {
        std::fprintf(stderr, "[sandbox] Could not open local MCP socket.\n");
        return 1;
    }
    const SandboxMcpTools tools = buildMcpTools(true);
    while (!sandboxStopRequested.load(std::memory_order_relaxed)) {
        mcpServer_.poll(tools);
        SDL_Delay(5);
    }
    shutdownGraphicsAndSubsystems();
    return 0;
}

void SandboxApplication::synchronizeInterface() {
    if (userInterfaceInitialized_) {
        userInterface_.synchronizeWorldState(world_);
        userInterface_.updateSurfaceInspector(surfaceInspectionReport_ ? &*surfaceInspectionReport_ : nullptr,
                                              surfaceInspectorVisible_, surfaceInspectionReportRevision_, world_,
                                              activeOptions_.hideUserInterface);
    }
}

void SandboxApplication::reportWorldOutcome(const SandboxWorldController::Result& outcome) {
    if (!outcome) {
        showToast(outcome.error(), true);
    }
}

void SandboxApplication::showToast(std::string message, bool isError) {
    toastState_.visible = true;
    toastState_.isError = isError;
    toastState_.message = std::move(message);
    toastState_.expiresAt = std::chrono::steady_clock::now() + std::chrono::milliseconds(isError ? 4500 : 2400);
    if (userInterfaceInitialized_) {
        userInterface_.updateToast(toastState_);
    }
}

void SandboxApplication::updateToastExpiry() {
    if (toastState_.visible && std::chrono::steady_clock::now() >= toastState_.expiresAt) {
        toastState_.visible = false;
        if (userInterfaceInitialized_) {
            userInterface_.updateToast(toastState_);
        }
    }
}

} // namespace derivean::sandbox
