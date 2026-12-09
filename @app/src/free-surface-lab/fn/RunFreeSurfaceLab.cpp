#include "free-surface-lab/fn/RunFreeSurfaceLab.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "free-surface-channel/fn/AdvanceFreeSurfaceChannel.hpp"
#include "free-surface-channel/fn/MeasureFreeSurfaceChannel.hpp"
#include "free-surface-lab/constant/FreeSurfaceLabFixture.hpp"
#include "free-surface-lab/fn/MakeFreeSurfaceLabState.hpp"
#include "free-surface-lab-view/fn/BuildFreeSurfaceLabFaces.hpp"
#include "input/service/DesktopEventQueue.hpp"
#include "input/viewport/fn/DesktopViewportMetrics.hpp"
#include "planet-surface-frame/fn/RenderPlanetSurfaceFrame.hpp"
#include "planet-surface-heating/fn/ComputeSurfaceEmissionRadiance.hpp"
#include "planet-surface-heating/schema/SurfaceHeatingPatch.hpp"
#include "planet-surface-input/schema/PlanetSurfaceInput.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "planet-surface-navigation/schema/SurfaceNavigation.hpp"
#include "planet-surface-teleport/service/SurfaceTeleport.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "surface-chunk-stream/fn/UpdateSurfaceChunkStream.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <SDL3/SDL.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <utility>

namespace derivean::application {

int runFreeSurfaceLab(SDL_Window* window) {
    using namespace freeSurfaceLab;
    using namespace engine::surfaceExplorer;
    using namespace simulation::freeSurfaceChannel;
    using TimeControl = orbit::DesktopTimeControl;
    using TimeAction = TimeControl::Action;

    input::DesktopEventQueue events;
    const auto viewport = input::readDesktopViewport(window);
    render::device::GraphicsDevice graphics;
    render::world::PlanetSurfaceRenderer renderer;
    ui::DiagnosticHud inspector;
    if (!viewport || !events.initialize(window) || !graphics.initialize(window) || !renderer.initialize(graphics) ||
        !inspector.initialize(graphics, viewport->pixelWidth, viewport->pixelHeight,
            input::computeWindowPixelDensity(*viewport), "ui/free-surface-lab.rml")) {
        std::fprintf(stderr, "[free surface] Could not initialize the scene: %s\n", SDL_GetError());
        return 1;
    }

    SurfaceExplorer camera;
    // Keep the whole cutaway visible from a slight angle above and to the side.
    camera.chartMeters = {0.18 * channelHalfLengthMeters, 1.4 * channelHalfLengthMeters};
    camera.altitudeMeters = 0.68 * channelHalfLengthMeters - eyeHeightMeters;
    camera.yawRadians = std::atan2(-camera.chartMeters.x, camera.chartMeters.y);
    camera.pitchRadians = std::atan2(channelGeometry.referenceDepthMeters - camera.altitudeMeters - eyeHeightMeters,
        glm::length(camera.chartMeters));
    SurfaceChunkStream stream{};
    updateSurfaceChunkStream(stream, camera.chartMeters);
    const SurfaceNavigation navigation{};
    const render::world::PlanetSurfaceMap unusedMap{};
    const PlanetSurfaceInput controls{.showVoxelGrid = false};
    SurfaceTeleport unusedTeleport;
    render::world::SurfaceHeatingPatch patch{};
    patch.relief.east = camera.east;
    patch.relief.up = camera.up;
    patch.relief.south = camera.south;
    patch.fixtureEmission = render::world::computeSurfaceEmissionRadiance(liquidTemperatureKelvin);

    bool flatStart = false;
    auto state = makeFreeSurfaceLabState(flatStart);
    auto initial = measureFreeSurfaceChannel(channelGeometry, state);
    auto faces = buildFreeSurfaceLabFaces(state);
    std::uint64_t steps = 0;
    double pendingSeconds = 0.0;
    bool playing = false;
    bool visible = true;
    auto lastTick = SDL_GetTicksNS();
    const auto reset = [&] {
        state = makeFreeSurfaceLabState(flatStart);
        initial = measureFreeSurfaceChannel(channelGeometry, state);
        steps = 0;
        pendingSeconds = 0.0;
        playing = false;
        faces = buildFreeSurfaceLabFaces(state);
    };

    const auto applyTimeControl = [&](const TimeControl& action) {
        switch (action.action) {
            case TimeAction::Reset: reset(); break;
            case TimeAction::Live: playing = true; break;
            case TimeAction::Pause:
            case TimeAction::Stop: playing = false; break;
            case TimeAction::Jump: pendingSeconds += action.durationSeconds; break;
        }
    };

    while (visible) {
        const auto now = SDL_GetTicksNS();
        const double realSeconds = static_cast<double>(now - lastTick) / static_cast<double>(SDL_NS_PER_SECOND);
        lastTick = now;
        SDL_Event event{};
        while (events.poll(event)) {
            switch (event.type) {
                case SDL_EVENT_QUIT:
                case SDL_EVENT_WINDOW_CLOSE_REQUESTED: visible = false; break;
                case SDL_EVENT_MOUSE_MOTION: inspector.processMouseMotion(event.motion.x, event.motion.y); break;
                case SDL_EVENT_MOUSE_BUTTON_DOWN:
                    if (event.button.button == SDL_BUTTON_LEFT) {
                        inspector.processMouseButtonDown(event.button.x, event.button.y, 0);
                    }
                    break;
                case SDL_EVENT_MOUSE_BUTTON_UP:
                    if (event.button.button == SDL_BUTTON_LEFT) {
                        inspector.processMouseButtonUp(event.button.x, event.button.y, 0);
                    }
                    break;
                case SDL_EVENT_WINDOW_PIXEL_SIZE_CHANGED:
                case SDL_EVENT_WINDOW_RESIZED:
                case SDL_EVENT_WINDOW_DISPLAY_SCALE_CHANGED:
                    if (const auto resized = input::readDesktopViewport(window)) {
                        inspector.resizeViewport(resized->pixelWidth, resized->pixelHeight, input::computeWindowPixelDensity(*resized));
                    }
                    break;
                case SDL_EVENT_KEY_DOWN:
                    if (event.key.repeat) break;
                    switch (event.key.key) {
                        case SDLK_F: flatStart = !flatStart; reset(); break;
                        case SDLK_R: applyTimeControl({TimeAction::Reset}); break;
                        case SDLK_1: applyTimeControl({TimeAction::Jump, 1.0}); break;
                        case SDLK_SPACE: applyTimeControl({playing ? TimeAction::Pause : TimeAction::Live}); break;
                        default: break;
                    }
                    break;
                default: break;
            }
            if (const auto action = inspector.consumePendingTimeControl()) {
                applyTimeControl(*action);
            }
        }
        if (!visible) break;
        // Bound catch-up after a stall. Only fixed simulation steps change the liquid state.
        if (playing) pendingSeconds += std::min(realSeconds, 0.1);
        const auto previousSteps = steps;
        while (pendingSeconds + simulationStepSeconds * 1.0e-12 >= simulationStepSeconds) {
            auto next = advanceFreeSurfaceChannel(channelGeometry, state, simulationStepSeconds);
            if (!next) {
                std::fprintf(stderr, "[free surface] The channel step could not be completed.\n");
                return 1;
            }
            state = std::move(*next);
            pendingSeconds = std::max(0.0, pendingSeconds - simulationStepSeconds);
            ++steps;
        }
        if (steps != previousSteps) faces = buildFreeSurfaceLabFaces(state);
        patch.fixtureFaces = faces;
        inspector.updateTelemetry({
            .isSimulationPaused = !playing,
            .worldElapsedSimulationClock = simulation::time::makeSimulationClock(static_cast<double>(steps) * simulationStepSeconds),
        });
        const auto balance = measureFreeSurfaceChannel(channelGeometry, state);
        const double centerDepth = channelGeometry.referenceDepthMeters + state.cellSurfaceOffsetsMeters[channelCellCount / 2];
        inspector.publishFreeSurfaceLab(flatStart, centerDepth,
            balance.massKilograms - initial.massKilograms, (balance.kineticEnergyJoules + balance.potentialEnergyJoules) -
                (initial.kineticEnergyJoules + initial.potentialEnergyJoules));
        if (!renderSurfaceFrame(window, graphics, renderer, inspector, camera, stream, navigation, 0.0f,
            patch, unusedMap, controls, unusedTeleport)) {
            std::fprintf(stderr, "[free surface] Could not draw the scene: %s\n", SDL_GetError());
            return 1;
        }
    }
    return 0;
}

} // namespace derivean::application
