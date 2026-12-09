#include "free-surface-lab/fn/RunFreeSurfaceLab.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "free-surface-inspector/schema/FreeSurfaceLabReading.hpp"
#include "free-surface-lab/constant/FreeSurfaceLabFixture.hpp"
#include "free-surface-lab/fn/MakeFreeSurfaceLabState.hpp"
#include "free-surface-lab/fn/MeasureFreeSurfaceLabEnergy.hpp"
#include "free-surface-lab-view/fn/BuildFreeSurfaceLabFaces.hpp"
#include "input/service/DesktopEventQueue.hpp"
#include "input/viewport/fn/DesktopViewportMetrics.hpp"
#include "layered-cooling-channel/fn/AdvanceLayeredChannel.hpp"
#include "layered-cooling-channel/fn/InitializeLayeredChannel.hpp"
#include "layered-cooling-channel/fn/ReadLayeredChannel.hpp"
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
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <utility>

namespace derivean::application {

int runFreeSurfaceLab(SDL_Window* window) {
    using namespace freeSurfaceLab;
    using namespace simulation::conductiveLayerColumn;
    using namespace simulation::layeredCoolingChannel;
    using namespace engine::surfaceExplorer;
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

    bool flatStart = false;
    auto state = initializeLayeredChannel(makeFreeSurfaceLabState(flatStart), channelGeometry.referenceDepthMeters, columnProperties);
    const auto relief = [&] {
        const auto surface = readLayeredChannelSurface(state, channelMassPerMeter, channelGeometry.referenceDepthMeters);
        const auto limits = std::ranges::minmax(surface.cellSurfaceOffsetsMeters);
        return limits.max - limits.min;
    };
    double initialEnergy = measureFreeSurfaceLabEnergyJoules(state);
    double initialRelief = relief();
    std::vector<render::world::SurfaceVoxelFace> faces;
    std::array<glm::vec3, channelCellCount> cellEmissions{};
    std::uint64_t steps = 0;
    double pendingLiveSeconds = 0.0;
    std::uint64_t pendingJumpSteps = 0;
    bool playing = false;
    bool visible = true;
    bool updated = true;
    bool solid = false;
    auto lastTick = SDL_GetTicksNS();
    const auto reset = [&] {
        state = initializeLayeredChannel(makeFreeSurfaceLabState(flatStart), channelGeometry.referenceDepthMeters, columnProperties);
        initialEnergy = measureFreeSurfaceLabEnergyJoules(state);
        initialRelief = relief();
        steps = 0;
        pendingLiveSeconds = 0.0;
        pendingJumpSteps = 0;
        playing = false;
        solid = false;
        updated = true;
    };

    const auto applyTimeControl = [&](const TimeControl& action) {
        switch (action.action) {
            case TimeAction::Reset: reset(); break;
            case TimeAction::Live: playing = !solid && pendingJumpSteps == 0; break;
            case TimeAction::Pause:
            case TimeAction::Stop:
                playing = false;
                pendingLiveSeconds = 0.0;
                pendingJumpSteps = 0;
                break;
            case TimeAction::Jump:
                playing = false;
                pendingLiveSeconds = 0.0;
                if (!solid) pendingJumpSteps += static_cast<std::uint64_t>(std::llround(action.durationSeconds / simulationStepSeconds));
                break;
        }
        updated = true;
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
                        case SDLK_2: applyTimeControl({TimeAction::Jump, 10.0}); break;
                        case SDLK_3: applyTimeControl({TimeAction::Jump, 60.0}); break;
                        case SDLK_4: applyTimeControl({TimeAction::Jump, 600.0}); break;
                        case SDLK_SPACE:
                            applyTimeControl({playing || pendingJumpSteps > 0 ? TimeAction::Pause : TimeAction::Live});
                            break;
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
        if (playing) pendingLiveSeconds += std::min(realSeconds, 0.1);
        // A time jump uses the same fixed steps within a short compute budget per frame.
        constexpr std::uint64_t jumpBudgetNanoseconds = 4 * SDL_NS_PER_MS;
        const auto simulationStart = SDL_GetTicksNS();
        while ((pendingJumpSteps > 0 || pendingLiveSeconds >= simulationStepSeconds) &&
            SDL_GetTicksNS() - simulationStart < jumpBudgetNanoseconds) {
            auto next = advanceLayeredChannel(channelGeometry, columnProperties, state, simulationStepSeconds);
            if (!next) {
                std::fprintf(stderr, "[free surface] The cooling step could not be completed.\n");
                return 1;
            }
            state = std::move(*next);
            if (pendingJumpSteps > 0) {
                --pendingJumpSteps;
            } else {
                pendingLiveSeconds -= simulationStepSeconds;
            }
            ++steps;
            updated = true;
            solid = std::ranges::all_of(state.columns, [](const auto& column) {
                return std::ranges::all_of(column, [](const auto& layer) { return layer.enthalpyJoules <= 0.0; });
            });
            if (solid) {
                playing = false;
                pendingLiveSeconds = 0.0;
                pendingJumpSteps = 0;
            }
        }
        if (updated) {
            const auto surface = readLayeredChannelSurface(state, channelMassPerMeter, channelGeometry.referenceDepthMeters);
            faces = buildFreeSurfaceLabFaces(surface);
            patch.fixtureFaces = faces;
            constexpr std::size_t centerCell = channelCellCount / 2;
            double centerBoundary = 0.0;
            for (std::size_t cell = 0; cell < cellEmissions.size(); ++cell) {
                const auto temperature = readRadiatingBoundaryKelvin(state.columns[cell].front(), columnProperties);
                if (!temperature) return 1;
                cellEmissions[cell] = render::world::computeSurfaceEmissionRadiance(*temperature);
                if (cell == centerCell) centerBoundary = *temperature;
            }
            patch.fixtureCellEmissions = cellEmissions;
            inspector.updateTelemetry({
                .isSimulationPaused = !playing,
                .worldElapsedSimulationClock = simulation::time::makeSimulationClock(static_cast<double>(steps) * simulationStepSeconds),
            });
            inspector.publishFreeSurfaceLab({
                .surfaceOffsetsMeters = surface.cellSurfaceOffsetsMeters,
                .centerLayers = state.columns[centerCell],
                .columnProperties = &columnProperties,
                .flatStart = flatStart,
                .jumping = pendingJumpSteps > 0,
                .solid = solid,
                .elapsedSeconds = static_cast<double>(steps) * simulationStepSeconds,
                .initialReliefMeters = initialRelief,
                .centerDepthMeters = channelGeometry.referenceDepthMeters + surface.cellSurfaceOffsetsMeters[centerCell],
                .surfaceTemperatureKelvin = centerBoundary,
                .peakFlowMetersPerSecond = measurePeakMobileSpeedMetersPerSecond(state),
                .radiatedJoules = state.radiatedJoules,
                .relativeEnergyDrift = (measureFreeSurfaceLabEnergyJoules(state) - initialEnergy) / initialEnergy,
            });
            updated = false;
        }
        if (!renderSurfaceFrame(window, graphics, renderer, inspector, camera, stream, navigation, 0.0f,
            patch, unusedMap, controls, unusedTeleport)) {
            std::fprintf(stderr, "[free surface] Could not draw the scene: %s\n", SDL_GetError());
            return 1;
        }
    }
    return 0;
}

} // namespace derivean::application
