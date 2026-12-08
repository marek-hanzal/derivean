#include "cooling-telemetry/fn/BuildCoolingDiagnostics.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "input/event/fn/HandleDesktopEvent.hpp"
#include "input/service/DesktopEventQueue.hpp"
#include "input/type/DesktopInputState.hpp"
#include "input/viewport/fn/DesktopViewportMetrics.hpp"
#include "radial-cooling/constant/ReferenceRadialProbe.hpp"
#include "radial-cooling/fn/EvaluateRadialCooling.hpp"
#include "thermal-globe/fn/DrawThermalGlobe.hpp"
#include "thermal-sphere/constant/ReferenceThermalSphere.hpp"
#include "thermal-sphere/fn/BuildSphericalThermalReservoir.hpp"
#include "time-jump/fn/ApplyDirectTimeJump.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <SDL3/SDL.h>
#include <SDL3/SDL_main.h>
#include <cstdio>

namespace {

int runDesktopWindow(SDL_Window* mainWindow) {
    using namespace derivean;

    application::input::DesktopEventQueue desktopEvents;
    if (!desktopEvents.initialize(mainWindow)) {
        std::fprintf(stderr, "[application] Could not initialize the desktop event queue: %s\n", SDL_GetError());
        return 1;
    }
    const auto initialViewport = application::input::readDesktopViewport(mainWindow);
    if (!initialViewport) {
        std::fprintf(stderr, "[application] Could not read window viewport: %s\n", SDL_GetError());
        return 1;
    }
    auto viewport = *initialViewport;

    render::device::GraphicsDevice graphicsDevice;
    if (!graphicsDevice.initialize(mainWindow)) {
        return 1;
    }
    auto* thermalPipeline = render::world::acquireThermalGlobePipeline(graphicsDevice);
    if (thermalPipeline == nullptr) {
        std::fprintf(stderr, "[application] Could not initialize the thermal globe pipeline: %s\n", SDL_GetError());
        return 1;
    }

    engine::world::SimulationWorldState worldState{};
    worldState.isSimulationPaused = true;
    constexpr auto& sphereProperties = simulation::thermalSphere::referenceThermalSphere;
    const auto sphere = simulation::thermalSphere::buildSphericalThermalReservoir(sphereProperties);
    const auto& reservoir = sphere.surfaceEnergyBudget;

    application::ui::DiagnosticHud diagnosticOverlay;
    if (!diagnosticOverlay.initialize(
            graphicsDevice, viewport.pixelWidth, viewport.pixelHeight,
            application::input::computeWindowPixelDensity(viewport), "ui/thermal-globe.rml"
        )) {
        return 1;
    }

    application::input::DesktopInputState inputState{};

    const auto evaluateCoolingAt = [&](double elapsedSeconds) {
        return simulation::radialCooling::evaluateRadialCooling(
            sphereProperties, elapsedSeconds, simulation::radialCooling::referenceInteriorProbeDepthMeters
        );
    };
    const auto initialCoolingState = evaluateCoolingAt(0.0);
    if (!initialCoolingState) {
        std::fprintf(stderr, "[application] Could not initialize radial cooling.\n");
        return 1;
    }
    auto coolingState = *initialCoolingState;
    const auto publishCoolingTelemetry = [&] {
        diagnosticOverlay.updateTelemetry({
            .isSimulationPaused = worldState.isSimulationPaused,
            .worldElapsedSimulationClock = worldState.elapsedSimulationClock,
            .radiatingBodyMassKilograms = sphere.massKilograms,
            .radiatingSurfaceTemperatureKelvin = coolingState.surface.temperatureKelvin,
            .radiatingSurfaceMeltFraction = coolingState.surfaceMeltFraction,
            .interiorTemperatures = coolingState.interior,
            .convectiveHeat = coolingState.convection,
            .planetDiagnostics = application::ui::buildCoolingDiagnostics(
                coolingState, sphere.radiatingAreaSquareMeters
            ),
        });
    };
    publishCoolingTelemetry();

    while (inputState.applicationRunning) {
        const double elapsedBeforeInput = worldState.elapsedSimulationSeconds;
        SDL_Event event{};
        while (desktopEvents.poll(event)) {
            if (event.type == SDL_EVENT_KEY_DOWN) {
                switch (event.key.key) {
                    case SDLK_F:
                    case SDLK_R:
                    case SDLK_1:
                    case SDLK_2:
                    case SDLK_3:
                    case SDLK_5:
                    case SDLK_7:
                        break;
                    default:
                        continue;
                }
            }
            application::input::handleDesktopEvent(
                event,
                mainWindow,
                diagnosticOverlay,
                worldState,
                inputState,
                viewport
            );
            engine::world::applyDirectTimeJump(worldState);
        }

        if (!inputState.applicationRunning) {
            break;
        }
        if (worldState.elapsedSimulationSeconds != elapsedBeforeInput) {
            const auto nextCoolingState = evaluateCoolingAt(worldState.elapsedSimulationSeconds);
            if (!nextCoolingState) {
                std::fprintf(stderr, "[application] Radial cooling failed at %.17g seconds.\n",
                    worldState.elapsedSimulationSeconds);
                return 1;
            }
            coolingState = *nextCoolingState;
            publishCoolingTelemetry();
        }
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commandBuffer == nullptr) {
            std::fprintf(stderr, "[application] Could not acquire a frame command buffer: %s\n", SDL_GetError());
            return 1;
        }
        SDL_GPUTexture* swapchainTexture = nullptr;
        std::uint32_t swapchainWidth = 0;
        std::uint32_t swapchainHeight = 0;
        if (!SDL_WaitAndAcquireGPUSwapchainTexture(
                commandBuffer, mainWindow, &swapchainTexture, &swapchainWidth, &swapchainHeight
            )) {
            std::fprintf(stderr, "[application] Could not acquire the swapchain image: %s\n", SDL_GetError());
            SDL_CancelGPUCommandBuffer(commandBuffer);
            return 1;
        }
        if (swapchainTexture != nullptr) {
            if (render::world::drawThermalGlobe(
                    commandBuffer, swapchainTexture, thermalPipeline, worldState.cameraState,
                    application::input::computeDrawableAspectRatio(swapchainWidth, swapchainHeight),
                    static_cast<float>(coolingState.surface.temperatureKelvin), static_cast<float>(reservoir.emissivity)
                )) {
                diagnosticOverlay.renderOverlay(commandBuffer, swapchainTexture);
            } else {
                const char* renderError = SDL_GetError();
                std::fprintf(stderr, "[application] Could not draw the thermal globe: %s\n", renderError);
                diagnosticOverlay.finishFrameSubmission(SDL_SubmitGPUCommandBuffer(commandBuffer));
                return 1;
            }
        }
        const bool frameSubmitted = SDL_SubmitGPUCommandBuffer(commandBuffer);
        diagnosticOverlay.finishFrameSubmission(frameSubmitted);
        if (!frameSubmitted) {
            std::fprintf(stderr, "[application] Could not submit the frame: %s\n", SDL_GetError());
            return 1;
        }
    }

    return 0;
}

} // namespace

int main(int /*argumentCount*/, char** /*argumentValues*/) {
    using namespace derivean;

    if (!SDL_Init(SDL_INIT_VIDEO)) {
        std::fprintf(stderr, "[application] SDL_Init failed: %s\n", SDL_GetError());
        return 1;
    }

    SDL_Window* mainWindow = SDL_CreateWindow(
        "DeRivean",
        1440,
        900,
        SDL_WINDOW_RESIZABLE | SDL_WINDOW_HIGH_PIXEL_DENSITY
    );
    if (mainWindow == nullptr) {
        std::fprintf(stderr, "[application] SDL_CreateWindow failed: %s\n", SDL_GetError());
        SDL_Quit();
        return 1;
    }
    const int exitCode = runDesktopWindow(mainWindow);
    SDL_DestroyWindow(mainWindow);
    SDL_Quit();
    return exitCode;
}
