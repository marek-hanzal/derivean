#include "closed-settling-inspector/fn/PublishClosedSettling.hpp"
#include "cooling-telemetry/fn/BuildCoolingDiagnostics.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "input/event/fn/HandleDesktopEvent.hpp"
#include "input/service/DesktopEventQueue.hpp"
#include "input/type/DesktopInputState.hpp"
#include "input/viewport/fn/DesktopViewportMetrics.hpp"
#include "mixture-inspector/fn/PublishMixtureCooling.hpp"
#include "preview-background/fn/ClearInspectorBackground.hpp"
#include "preview-window/fn/SelectPreview.hpp"
#include "radial-cooling/constant/ReferenceRadialProbe.hpp"
#include "radial-cooling/fn/EvaluateRadialCooling.hpp"
#include "segregation-inspector/fn/PublishSegregationComparison.hpp"
#include "settled-cooling-inspector/fn/PublishSettledCooling.hpp"
#include "settling-enthalpy-inspector/fn/PublishCoupledSettling.hpp"
#include "thermal-globe/fn/DrawThermalGlobe.hpp"
#include "thermal-sphere/constant/ReferenceThermalSphere.hpp"
#include "thermal-sphere/fn/BuildSphericalThermalReservoir.hpp"
#include "time-jump/fn/ApplyDirectTimeJump.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <SDL3/SDL.h>
#include <SDL3/SDL_main.h>
#include <cstdio>
#include <string_view>

namespace {

using derivean::application::Preview;
using derivean::application::PreviewWindow;

int runDesktopWindow(SDL_Window* mainWindow, const PreviewWindow& previewWindow) {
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
    const Preview preview = previewWindow.kind;
    const bool drawGlobe = preview == Preview::Globe || preview == Preview::SettledCooling;
    auto* thermalPipeline = drawGlobe ? render::world::acquireThermalGlobePipeline(graphicsDevice) : nullptr;
    if (drawGlobe && thermalPipeline == nullptr) {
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
            application::input::computeWindowPixelDensity(viewport), previewWindow.documentPath
        )) {
        return 1;
    }

    application::input::DesktopInputState inputState{};

    double surfaceTemperatureKelvin = sphereProperties.initialTemperatureKelvin;
    double heatRemovedJoules = 0.0;
    const auto publishPreview = [&]() {
        if (preview == Preview::Mixture) {
            const auto acceptedHeat = application::ui::publishMixtureCooling(diagnosticOverlay, heatRemovedJoules);
            if (!acceptedHeat) {
                return false;
            }
            heatRemovedJoules = *acceptedHeat;
            return true;
        }
        engine::world::FrameDiagnosticReport report{
            .isSimulationPaused = worldState.isSimulationPaused,
            .worldElapsedSimulationClock = worldState.elapsedSimulationClock,
        };
        if (preview == Preview::SettledCooling) {
            diagnosticOverlay.updateTelemetry(report);
            const auto temperature = application::ui::publishSettledCooling(diagnosticOverlay, worldState.elapsedSimulationSeconds);
            if (!temperature) {
                return false;
            }
            surfaceTemperatureKelvin = *temperature;
            return true;
        }
        if (!drawGlobe) {
            diagnosticOverlay.updateTelemetry(report);
            if (preview == Preview::ClosedSphere) {
                return application::ui::publishClosedSettling(diagnosticOverlay, worldState.elapsedSimulationSeconds);
            }
            return preview == Preview::Segregation ?
                application::ui::publishSegregationComparison(diagnosticOverlay, worldState.elapsedSimulationSeconds) :
                application::ui::publishCoupledSettling(diagnosticOverlay, worldState.elapsedSimulationSeconds);
        }
        const auto coolingState = simulation::radialCooling::evaluateRadialCooling(
            sphereProperties, worldState.elapsedSimulationSeconds, simulation::radialCooling::referenceInteriorProbeDepthMeters
        );
        if (!coolingState) {
            return false;
        }
        surfaceTemperatureKelvin = coolingState->surface.temperatureKelvin;
        report.radiatingBodyMassKilograms = sphere.massKilograms;
        report.radiatingSurfaceTemperatureKelvin = surfaceTemperatureKelvin;
        report.radiatingSurfaceMeltFraction = coolingState->surfaceMeltFraction;
        report.interiorTemperatures = coolingState->interior;
        report.convectiveHeat = coolingState->convection;
        report.planetDiagnostics = application::ui::buildCoolingDiagnostics(*coolingState, sphere.radiatingAreaSquareMeters);
        diagnosticOverlay.updateTelemetry(report);
        return true;
    };
    if (!publishPreview()) {
        std::fprintf(stderr, "[application] Could not initialize the simulation preview.\n");
        return 1;
    }

    while (inputState.applicationRunning) {
        const double elapsedBeforeInput = worldState.elapsedSimulationSeconds;
        const double heatBeforeInput = heatRemovedJoules;
        SDL_Event event{};
        while (desktopEvents.poll(event)) {
            if (event.type == SDL_EVENT_KEY_DOWN) {
                if (preview == Preview::Mixture) {
                    continue;
                }
                switch (event.key.key) {
                    case SDLK_R:
                    case SDLK_1:
                    case SDLK_2:
                    case SDLK_3:
                        break;
                    case SDLK_F:
                    case SDLK_5:
                    case SDLK_7:
                        if (!drawGlobe) {
                            continue;
                        }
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
            if (const auto heatControl = diagnosticOverlay.consumePendingMixtureHeatControl()) {
                using HeatAction = application::ui::MixtureHeatControl::Action;
                heatRemovedJoules = heatControl->action == HeatAction::Reset ? 0.0 : heatRemovedJoules + heatControl->removalJoules;
            }
        }

        if (!inputState.applicationRunning) {
            break;
        }
        const bool changed = worldState.elapsedSimulationSeconds != elapsedBeforeInput || heatRemovedJoules != heatBeforeInput;
        if (changed && !publishPreview()) {
            std::fprintf(stderr, "[application] Could not compute the simulation preview at %.17g seconds.\n",
                worldState.elapsedSimulationSeconds);
            return 1;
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
            const bool drewPreview = drawGlobe ? render::world::drawThermalGlobe(
                commandBuffer, swapchainTexture, thermalPipeline, worldState.cameraState,
                application::input::computeDrawableAspectRatio(swapchainWidth, swapchainHeight),
                static_cast<float>(surfaceTemperatureKelvin), static_cast<float>(reservoir.emissivity)
            ) : application::ui::clearInspectorBackground(commandBuffer, swapchainTexture);
            if (drewPreview) {
                diagnosticOverlay.renderOverlay(commandBuffer, swapchainTexture);
            } else {
                const char* renderError = SDL_GetError();
                std::fprintf(stderr, "[application] Could not draw the simulation preview: %s\n", renderError);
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

int main(int argumentCount, char** argumentValues) {
    const std::string_view argument = argumentCount > 1 ? argumentValues[1] : "";
    const auto& preview = derivean::application::selectPreview(argument);

    if (!SDL_Init(SDL_INIT_VIDEO)) {
        std::fprintf(stderr, "[application] SDL_Init failed: %s\n", SDL_GetError());
        return 1;
    }

    SDL_Window* mainWindow = SDL_CreateWindow(
        preview.title,
        1440,
        900,
        SDL_WINDOW_RESIZABLE | SDL_WINDOW_HIGH_PIXEL_DENSITY
    );
    if (mainWindow == nullptr) {
        std::fprintf(stderr, "[application] SDL_CreateWindow failed: %s\n", SDL_GetError());
        SDL_Quit();
        return 1;
    }
    const int exitCode = runDesktopWindow(mainWindow, preview);
    SDL_DestroyWindow(mainWindow);
    SDL_Quit();
    return exitCode;
}
