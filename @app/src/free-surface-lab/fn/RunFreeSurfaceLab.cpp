// 339 lines. The scene loop runs one channel and publishes its accepted state to all clients.
#include "free-surface-lab/fn/RunFreeSurfaceLab.hpp"

#include "free-surface-hydroelastic/constant/FreeSurfaceHydroelasticFixture.hpp"
#include "free-surface-hydroelastic/fn/AdvanceFreeSurfaceHydroelasticLab.hpp"
#include "free-surface-lab-mcp/fn/ReadFreeSurfaceLabMcp.hpp"
#include "mcp/service/McpSession.hpp"
#include "mcp/type/McpTools.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "free-surface-bending/fn/EvaluateFreeSurfaceBendingTrial.hpp"
#include "free-surface-lab/constant/FreeSurfaceLabFixture.hpp"
#include "free-surface-lab/fn/MakeFreeSurfaceLabState.hpp"
#include "free-surface-lab/fn/MeasureFreeSurfaceLabEnergy.hpp"
#include "free-surface-lab-step/fn/AdvanceFreeSurfaceLabStep.hpp"
#include "free-surface-lab-view/fn/MakeFreeSurfaceLabCamera.hpp"
#include "free-surface-lab-view/fn/PublishFreeSurfaceLabFrame.hpp"
#include "input/service/DesktopEventQueue.hpp"
#include "input/viewport/fn/DesktopViewportMetrics.hpp"
#include "layered-cooling-channel/fn/InitializeLayeredChannel.hpp"
#include "layered-cooling-channel/fn/ReadLayeredChannel.hpp"
#include "planet-surface-frame/fn/RenderPlanetSurfaceFrame.hpp"
#include "planet-surface-heating/schema/SurfaceHeatingPatch.hpp"
#include "planet-surface-input/schema/PlanetSurfaceInput.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "planet-surface-navigation/schema/SurfaceNavigation.hpp"
#include "planet-surface-teleport/service/SurfaceTeleport.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "space-sky/fn/BuildPreviewSpaceSkyLayout.hpp"
#include "surface-chunk-stream/fn/UpdateSurfaceChunkStream.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <SDL3/SDL.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <exception>
#include <utility>

namespace derivean::application {
int runFreeSurfaceLab(SDL_Window* window, McpSession* mcp) try {
    using namespace freeSurfaceLab;
    using namespace freeSurfaceThermalOnset;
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
            input::computeWindowPixelDensity(*viewport), "ui/free-surface-lab.rml") ||
        !inspector.initializeFreeSurfaceBendingControls() || !inspector.initializeFreeSurfaceCrackContactControls()) {
        std::fprintf(stderr, "[free surface] Could not initialize the scene: %s\n", SDL_GetError());
        return 1;
    }

    const auto camera = makeFreeSurfaceLabCamera();
    SurfaceChunkStream stream{};
    updateSurfaceChunkStream(stream, camera.chartMeters);
    const SurfaceNavigation navigation{};
    const auto skyLayout = render::world::buildPreviewSpaceSkyLayout();
    const render::world::PlanetSurfaceMap unusedMap{};
    const PlanetSurfaceInput controls{.showVoxelGrid = false};
    SurfaceTeleport unusedTeleport;
    render::world::SurfaceHeatingPatch patch{};
    patch.relief.east = camera.east;
    patch.relief.up = camera.up;
    patch.relief.south = camera.south;

    bool flatStart = false;
    std::optional<FreeSurfaceHydroelasticLab> hydroelastic;
    auto state = initializeLayeredChannel(makeFreeSurfaceLabState(flatStart), channelGeometry.referenceDepthMeters, columnProperties);
    LayeredCoolingChannelState trial;
    LayeredCoolingChannelWorkspace workspace;
    const auto relief = [&] {
        const auto surface = readLayeredChannelSurface(state, channelMassPerMeter, channelGeometry.referenceDepthMeters);
        const auto limits = std::ranges::minmax(surface.cellSurfaceOffsetsMeters);
        return limits.max - limits.min;
    };
    const auto measureEnergy = [&] {
        return hydroelastic ? measureFreeSurfaceLabThermalEnergyJoules(state) + measureHydroelasticMechanicalEnergyJoules(*hydroelastic) :
            measureFreeSurfaceLabEnergyJoules(state);
    };
    double initialEnergy = measureEnergy();
    double initialRelief = relief();
    std::vector<render::world::SurfaceVoxelFace> faces;
    std::array<glm::vec3, channelCellCount> cellEmissions{};
    std::uint64_t steps = 0;
    constexpr auto coveredTrialSteps = static_cast<std::uint64_t>(coveredTrialDurationSeconds / simulationStepSeconds + 0.5);
    static_assert(coveredTrialSteps * simulationStepSeconds == coveredTrialDurationSeconds);
    const auto coveredTrialComplete = [&] { return hydroelastic && steps == coveredTrialSteps; };
    double pendingLiveSeconds = 0.0;
    std::uint64_t pendingJumpSteps = 0;
    bool playing = false;
    bool visible = true;
    bool updated = true;
    bool solid = false;
    FreeSurfaceBendingTrial bending;
    FreeSurfaceThermalOnsetHistory thermalOnset;
    simulation::liveCoolingLid::LiveCoolingLidState liveLid;
    auto lastTick = SDL_GetTicksNS();
    const auto resetProfile = [&](bool covered, bool flat) {
        auto prepared = covered ? prepareFreeSurfaceHydroelasticLab(flat) : std::nullopt;
        if (covered && !prepared) return false;
        hydroelastic = std::move(prepared);
        flatStart = flat;
        if (hydroelastic) projectFreeSurfaceHydroelasticLayers(*hydroelastic, state);
        else state = initializeLayeredChannel(makeFreeSurfaceLabState(flatStart), channelGeometry.referenceDepthMeters, columnProperties);
        initialEnergy = measureEnergy();
        initialRelief = relief();
        steps = 0;
        pendingLiveSeconds = 0.0;
        pendingJumpSteps = 0;
        playing = false;
        solid = false;
        bending = {};
        thermalOnset = {};
        liveLid = {};
        updated = true;
        return true;
    };
    const auto reset = [&] { return resetProfile(hydroelastic.has_value(), flatStart); };

    const auto applyTimeControl = [&](const TimeControl& action) {
        switch (action.action) {
            case TimeAction::Reset:
                if (!reset()) std::fprintf(stderr, "[free surface] Could not reset the lab profile.\n");
                break;
            case TimeAction::Live:
                playing = !solid && !coveredTrialComplete() && pendingJumpSteps == 0;
                if (playing) bending = {};
                break;
            case TimeAction::Pause:
            case TimeAction::Stop:
                playing = false;
                pendingLiveSeconds = 0.0;
                pendingJumpSteps = 0;
                break;
            case TimeAction::Jump:
                playing = false;
                pendingLiveSeconds = 0.0;
                if (!solid) {
                    pendingJumpSteps += static_cast<std::uint64_t>(std::llround(action.durationSeconds / simulationStepSeconds));
                    if (hydroelastic) pendingJumpSteps = std::min(pendingJumpSteps, coveredTrialSteps - steps);
                    bending = {};
                }
                break;
        }
        updated = true;
    };

    const McpTools mcpTools{
        .minimumStepSeconds = simulationStepSeconds,
        .maximumStepSeconds = 600.0, // Same per-command budget as the longest lab time control.
        .readingsDescription =
            "The lab stops at status solid. Surface offsets are cell heights relative to referenceDepthMeters, in west-to-east order. "
            "Each cell spans cellLengthMeters. Peak mobile speed is the instantaneous maximum on interior faces. "
            "Relative energy drift divides the change in stored plus emitted energy by initial energy. "
            "The liveLid bonds and mechanical ledger advance each tick. Crack bridge readings describe frozen-snapshot trials. "
            "Local pressure compares an intact face and a prepared open face under the same captured pressure. "
            "In covered profiles hydroelastic pressure comes from the live liquid and lid solve, reported at the last step midpoint. "
            "The covered trial reaches status complete at four seconds.",
        .readState = [&] {
            const double elapsedSeconds = static_cast<double>(steps) * simulationStepSeconds;
            return nlohmann::json{
                {"scene", "free_surface_lab"},
                {"profile", hydroelastic ? (flatStart ? "covered_flat" : "covered") : (flatStart ? "flat" : "raised")},
                {"status", solid ? "solid" : coveredTrialComplete() ? "complete" : pendingJumpSteps > 0 ? "computing" : "ready"},
                {"running", playing},
                {"elapsedSeconds", elapsedSeconds},
                {"targetSeconds", static_cast<double>(steps + pendingJumpSteps) * simulationStepSeconds},
                {"fixedStepSeconds", simulationStepSeconds},
                {"physics", readFreeSurfaceLabMcp(state, thermalOnset, liveLid, elapsedSeconds, initialRelief, initialEnergy,
                    hydroelastic ? &*hydroelastic : nullptr)},
            };
        },
        .step = [&](double seconds) -> const char* {
            if (solid) return "The lab is fully solid. Reset it before stepping again.";
            if (coveredTrialComplete()) return "The covered trial is complete. Reset it before stepping again.";
            if (pendingJumpSteps > 0) return "A step is already computing. Poll game_get_state.";
            applyTimeControl({TimeAction::Jump, seconds});
            return nullptr;
        },
        .setRunning = [&](bool running) -> const char* {
            if (running && solid) return "The lab is fully solid. Reset it before running again.";
            if (running && coveredTrialComplete()) return "The covered trial is complete. Reset it before running again.";
            if (running && pendingJumpSteps > 0) return "A step is already computing. Poll game_get_state.";
            applyTimeControl({running ? TimeAction::Live : TimeAction::Pause});
            return nullptr;
        },
        .reset = [&] { applyTimeControl({TimeAction::Reset}); },
        .setLabProfile = [&](FreeSurfaceLabProfile profile) {
            return resetProfile(profile == FreeSurfaceLabProfile::Covered || profile == FreeSurfaceLabProfile::CoveredFlat,
                profile == FreeSurfaceLabProfile::Flat || profile == FreeSurfaceLabProfile::CoveredFlat);
        },
    };

    const auto evaluateBending = [&](FreeSurfaceBendingAction action) {
        if (hydroelastic) return;
        applyTimeControl({TimeAction::Pause});
        bending = evaluateFreeSurfaceBendingTrial(state, action);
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
                    if (event.key.repeat || inspector.handleFreeSurfaceCrackContactKey(event.key.key)) break;
                    switch (event.key.key) {
                        case SDLK_F:
                            if (!resetProfile(hydroelastic.has_value(), !flatStart)) return 1;
                            break;
                        case SDLK_H:
                            if (!resetProfile(!hydroelastic.has_value(), flatStart)) return 1;
                            break;
                        case SDLK_R: applyTimeControl({TimeAction::Reset}); break;
                        case SDLK_B: evaluateBending(FreeSurfaceBendingAction::ApplyWaveLoad); break;
                        case SDLK_N: evaluateBending(FreeSurfaceBendingAction::RemoveWaveLoad); break;
                        case SDLK_1: applyTimeControl({TimeAction::Jump, 1.0}); break;
                        case SDLK_2: applyTimeControl({TimeAction::Jump, 10.0}); break;
                        case SDLK_3: applyTimeControl({TimeAction::Jump, 60.0}); break;
                        case SDLK_4: applyTimeControl({TimeAction::Jump, 600.0}); break;
                        case SDLK_5: applyTimeControl({TimeAction::Jump, 0.1}); break;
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
            if (const auto action = inspector.takeFreeSurfaceBendingAction()) evaluateBending(*action);
        }
        if (!visible || (mcp && !mcp->poll(mcpTools))) break;
        // Bound catch-up after a stall and budget fixed steps per frame, even during a jump.
        if (playing) pendingLiveSeconds += std::min(realSeconds, 0.1);
        constexpr std::uint64_t jumpBudgetNanoseconds = 4 * SDL_NS_PER_MS;
        const auto simulationStart = SDL_GetTicksNS();
        while ((pendingJumpSteps > 0 || pendingLiveSeconds >= simulationStepSeconds) &&
            SDL_GetTicksNS() - simulationStart < jumpBudgetNanoseconds) {
            const double nextTime = static_cast<double>(steps + 1U) * simulationStepSeconds;
            const bool advanced = hydroelastic ? advanceFreeSurfaceHydroelasticLab(*hydroelastic) :
                advanceFreeSurfaceLabStep(state, trial, workspace, thermalOnset, liveLid, nextTime);
            if (!advanced) {
                std::fprintf(stderr, "[free surface] The channel step could not be completed.\n");
                return 1;
            }
            if (hydroelastic) projectFreeSurfaceHydroelasticLayers(*hydroelastic, state);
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
            if (solid || coveredTrialComplete()) {
                playing = false;
                pendingLiveSeconds = 0.0;
                pendingJumpSteps = 0;
            }
        }
        if (updated) {
            const double elapsedSeconds = static_cast<double>(steps) * simulationStepSeconds;
            if (!publishFreeSurfaceLabFrame(inspector, state, {
                .flatStart = flatStart,
                .covered = hydroelastic.has_value(),
                .jumping = pendingJumpSteps > 0,
                .solid = solid,
                .complete = coveredTrialComplete(),
                .elapsedSeconds = elapsedSeconds,
                .initialReliefMeters = initialRelief,
                .radiatedJoules = state.radiatedJoules,
                .relativeEnergyDrift = (measureEnergy() - initialEnergy) / initialEnergy,
                .lidPressureAnomaliesPascals = hydroelastic ?
                    std::span<const double>(hydroelastic->current.lidPressureAnomaliesPascals) : std::span<const double>{},
            }, thermalOnset, liveLid, faces, cellEmissions)) {
                std::fprintf(stderr, "[free surface] Could not publish the thermal view.\n");
                return 1;
            }
            patch.fixtureFaces = faces;
            patch.fixtureCellEmissions = cellEmissions;
            inspector.updateTelemetry({
                .isSimulationPaused = !playing,
                .worldElapsedSimulationClock = simulation::time::makeSimulationClock(elapsedSeconds),
            });
            inspector.publishFreeSurfaceBending(bending);
            updated = false;
        }
        if (!renderSurfaceFrame(window, graphics, renderer, inspector, camera, stream, navigation, 0.0f,
            patch, unusedMap, controls, unusedTeleport, skyLayout)) {
            std::fprintf(stderr, "[free surface] Could not draw the scene: %s\n", SDL_GetError());
            return 1;
        }
    }
    return 0;
} catch (const std::exception& error) {
    std::fprintf(stderr, "[free surface] Gameplay failed: %s\n", error.what());
    return 1;
}

} // namespace derivean::application
