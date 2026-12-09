#include "planet-surface/fn/RunPlanetSurface.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "input/service/DesktopEventQueue.hpp"
#include "input/viewport/fn/DesktopViewportMetrics.hpp"
#include "planet-surface-clock/service/SurfaceCoolingWorker.hpp"
#include "planet-surface-input/fn/HandlePlanetSurfaceInput.hpp"
#include "planet-surface-navigation/fn/HandleSurfaceNavigation.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "post-impact-cooling/fn/EvaluatePostImpactCooling.hpp"
#include "post-impact-initial-state/constant/PostImpactReference.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-chunk-stream/fn/UpdateSurfaceChunkStream.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::application {

namespace {

using namespace engine::surfaceExplorer;
using TimeAction = orbit::DesktopTimeControl::Action;
constexpr double radiusMeters = simulation::postImpact::surfaceRadiusMeters;

[[nodiscard]] SurfaceExplorer buildSurfaceSpawn() noexcept {
    // Start in direct sunlight under the reference sky.
    return placeSurfaceExplorer({-std::sqrt(3.0) / 2.0, 0.5, 0.0});
}

[[nodiscard]] bool renderSurfaceFrame(SDL_Window* window, render::device::GraphicsDevice& graphicsDevice,
    render::world::PlanetSurfaceRenderer& renderer, ui::DiagnosticHud& inspector, const SurfaceExplorer& explorer,
    const SurfaceChunkStream& stream, const SurfaceNavigation& navigation, float temperatureKelvin) {
    auto* commands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (commands == nullptr) return false;
    SDL_GPUTexture* screen = nullptr;
    std::uint32_t width = 0;
    std::uint32_t height = 0;
    if (!SDL_WaitAndAcquireGPUSwapchainTexture(commands, window, &screen, &width, &height)) {
        SDL_CancelGPUCommandBuffer(commands);
        return false;
    }
    bool drawn = true;
    if (screen != nullptr) {
        const float aspectRatio = input::computeDrawableAspectRatio(width, height);
        if (navigation.opened) {
            drawn = renderer.drawNavigationGlobe(commands, screen, navigation.camera, aspectRatio, temperatureKelvin,
                static_cast<float>(simulation::postImpact::bareSurfaceEmissivity), surfaceExplorerDirection(explorer, radiusMeters));
        } else {
            auto* depth = graphicsDevice.prepareDepthTarget(width, height);
            drawn = depth != nullptr && renderer.draw(commands, screen, depth, explorer, stream,
                radiusMeters, temperatureKelvin, aspectRatio);
        }
        if (drawn) {
            inspector.renderOverlay(commands, screen);
        }
    } else {
        SDL_Delay(16U);
    }
    // A command buffer with a swapchain attachment must be submitted even on draw failure.
    const bool submitted = SDL_SubmitGPUCommandBuffer(commands);
    inspector.finishFrameSubmission(submitted);
    return drawn && submitted;
}

} // namespace

int runPlanetSurface(SDL_Window* window) {
    auto viewport = input::readDesktopViewport(window);
    input::DesktopEventQueue events;
    if (!viewport || !events.initialize(window)) {
        std::fprintf(stderr, "[surface] Desktop initialization failed: %s\n", SDL_GetError());
        return 1;
    }
    render::device::GraphicsDevice graphicsDevice;
    render::world::PlanetSurfaceRenderer renderer;
    ui::DiagnosticHud inspector;
    if (!graphicsDevice.initialize(window) || !renderer.initialize(graphicsDevice) ||
        !inspector.initialize(graphicsDevice, viewport->pixelWidth, viewport->pixelHeight,
                               input::computeWindowPixelDensity(*viewport), "ui/planet-surface.rml")) {
        std::fprintf(stderr, "[surface] Renderer initialization failed: %s\n", SDL_GetError());
        return 1;
    }

    const auto initialPlanet = simulation::postImpact::evaluatePostImpactCooling(0.0);
    if (!initialPlanet) {
        std::fprintf(stderr, "[surface] Could not initialize the post-impact planet.\n");
        return 1;
    }
    auto explorer = buildSurfaceSpawn();
    SurfaceChunkStream stream{};
    PlanetSurfaceInput controls;
    SurfaceNavigation navigation;
    SurfaceCoolingWorker coolingWorker;
    double temperatureKelvin = initialPlanet->surfaceTemperatureKelvin;
    double confirmedSeconds = 0.0;
    double targetSeconds = 0.0;
    constexpr double liveRefreshSeconds = 0.25;
    bool runningClock = false;
    bool computing = false;
    bool failed = false;
    const auto requestCooling = [&](double seconds) {
        computing = true;
        failed = false;
        coolingWorker.request(seconds);
    };
    constexpr double surfaceGravity = simulation::gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared *
        simulation::postImpact::totalMassKilograms / (radiusMeters * radiusMeters);
    // Keep the entire geometric horizon inside the streamed chart, even just before reanchoring.
    const double chartHorizonMeters = outerSurfaceChartExtentMeters - reanchorDistanceMeters - surfaceStreamAnchorStepMeters;
    const double maximumAltitudeMeters = std::hypot(radiusMeters, chartHorizonMeters) - radiusMeters - eyeHeightMeters;
    auto previousFrame = SDL_GetTicksNS();
    while (controls.running) {
        const auto now = SDL_GetTicksNS();
        const double realSeconds = static_cast<double>(now - previousFrame) / static_cast<double>(SDL_NS_PER_SECOND);
        previousFrame = now;
        SDL_Event event{};
        while (events.poll(event)) {
            if (event.type == SDL_EVENT_WINDOW_PIXEL_SIZE_CHANGED || event.type == SDL_EVENT_WINDOW_RESIZED ||
                event.type == SDL_EVENT_WINDOW_DISPLAY_SCALE_CHANGED) {
                if (const auto resized = input::readDesktopViewport(window)) {
                    viewport = resized;
                    inspector.resizeViewport(resized->pixelWidth, resized->pixelHeight, input::computeWindowPixelDensity(*resized));
                }
            }
            if (event.type == SDL_EVENT_KEY_DOWN && event.key.key == SDLK_0 && !event.key.repeat) {
                runningClock = !runningClock;
                continue;
            }
            if (handleSurfaceNavigation(event, window, *viewport, inspector, navigation, controls, explorer, radiusMeters)) continue;
            const auto timeControl = handlePlanetSurfaceInput(event, window, inspector, explorer, controls);
            if (!timeControl) continue;
            switch (timeControl->action) {
                case TimeAction::Reset:
                    temperatureKelvin = initialPlanet->surfaceTemperatureKelvin;
                    targetSeconds = confirmedSeconds = 0.0;
                    runningClock = false;
                    computing = failed = false;
                    coolingWorker.discardPending();
                    break;
                case TimeAction::Jump:
                    targetSeconds += timeControl->durationSeconds;
                    requestCooling(targetSeconds);
                    break;
                case TimeAction::Live:
                    runningClock = true;
                    break;
                case TimeAction::Pause:
                case TimeAction::Stop:
                    runningClock = false;
                    break;
            }
        }
        if (!controls.running) break;

        if (const auto result = coolingWorker.takeReady()) {
            computing = false;
            if (result->cooling) {
                confirmedSeconds = result->seconds;
                temperatureKelvin = result->cooling->surfaceTemperatureKelvin;
            } else {
                failed = true;
                runningClock = false;
                targetSeconds = confirmedSeconds;
                std::fprintf(stderr, "[surface] Cooling failed at %.17g seconds.\n", result->seconds);
            }
        }
        if (runningClock) {
            targetSeconds += realSeconds;
            if (!computing && targetSeconds - confirmedSeconds >= liveRefreshSeconds) {
                requestCooling(targetSeconds);
            }
        }

        if (!navigation.opened) {
            advanceSurfaceExplorer(explorer, readPlanetSurfaceMotion(controls), radiusMeters, surfaceGravity,
                                   maximumAltitudeMeters, std::min(realSeconds, 0.1));
            updateSurfaceChunkStream(stream, explorer.chartMeters);
        }
        inspector.updateTelemetry({
            .isSimulationPaused = !runningClock,
            .worldElapsedSimulationClock = simulation::time::makeSimulationClock(confirmedSeconds),
        });
        inspector.publishPlanetSurfaceReadings(temperatureKelvin, explorer.altitudeMeters, explorer.flying,
            runningClock, computing, failed, renderer.visibleChunkCount(), navigation.opened);
        if (!renderSurfaceFrame(window, graphicsDevice, renderer, inspector, explorer, stream, navigation, static_cast<float>(temperatureKelvin))) {
            std::fprintf(stderr, "[surface] Could not draw the frame: %s\n", SDL_GetError());
            return 1;
        }
    }
    return 0;
}

} // namespace derivean::application
