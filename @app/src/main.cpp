#include "device/service/GraphicsDevice.hpp"
#include "input/event/fn/HandleDesktopEvent.hpp"
#include "input/service/DesktopEventQueue.hpp"
#include "input/type/DesktopInputState.hpp"
#include "input/viewport/fn/DesktopViewportMetrics.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "thermal-globe/fn/DrawThermalGlobe.hpp"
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
    const auto& configuration = worldState.planetConfiguration;
    const auto material = simulation::material::getMaterialProperties(
        simulation::material::extractBaseMaterial(configuration.primaryFluidMaterial)
    );
    const float surfaceTemperatureKelvin = static_cast<float>(configuration.initialMeanTemperatureKelvin);
    const float emissivity = static_cast<float>(material.thermalEmissivity);

    application::ui::DiagnosticHud diagnosticOverlay;
    if (!diagnosticOverlay.initialize(
            graphicsDevice, viewport.pixelWidth, viewport.pixelHeight,
            application::input::computeWindowPixelDensity(viewport), "ui/thermal-globe.rml"
        )) {
        return 1;
    }

    application::input::DesktopInputState inputState{};

    engine::world::FrameDiagnosticReport report{};
    report.planetDiagnostics.meanTemperatureKelvin = surfaceTemperatureKelvin;
    diagnosticOverlay.updateTelemetry(report);

    while (inputState.applicationRunning) {
        SDL_Event event{};
        while (desktopEvents.poll(event)) {
            if (event.type == SDL_EVENT_KEY_DOWN && event.key.key != SDLK_F) {
                continue;
            }
            application::input::handleDesktopEvent(
                event,
                mainWindow,
                diagnosticOverlay,
                worldState,
                inputState,
                viewport
            );
        }

        if (!inputState.applicationRunning) {
            break;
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
                    surfaceTemperatureKelvin, emissivity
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
