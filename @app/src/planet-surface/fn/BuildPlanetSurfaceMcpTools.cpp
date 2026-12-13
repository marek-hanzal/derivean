#include "planet-surface/fn/BuildPlanetSurfaceMcpTools.hpp"

#include "geography/fn/GeographicCoordinates.hpp"
#include "orbit/time/schema/DesktopTimeControl.hpp"
#include "planet-cell-mcp/fn/QueryPlanetCellsMcp.hpp"
#include "planet-cell-mcp/fn/ReadPlanetCellMcp.hpp"
#include "planet-checkpoint/fn/CheckpointControl.hpp"
#include "planet-event-mcp/fn/ReadPlanetEventsMcp.hpp"
#include "planet-probe/fn/DescribeVoxel.hpp"
#include "planet-session/fn/PlanetInputs.hpp"
#include "planet-session/fn/ReadIncidentSolarEnergy.hpp"
#include "planet-surface-input/fn/QueuePlanetSurfaceMotion.hpp"
#include "planet-surface-mcp/fn/BuildPlanetMcpState.hpp"
#include "planet-surface/fn/AdvancePlanetSurfaceTimeline.hpp"
#include "planet-surface/fn/PublishPlanetSurfaceFrame.hpp"
#include "surface-control-mcp/fn/ControlPlayerMcp.hpp"
#include "surface-control-mcp/fn/DescribePlayerControls.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/fn/SurfaceVoxel.hpp"
#include "surface-visit-mcp/fn/VisitSurfaceMcp.hpp"

#include "planet-view-mcp/fn/PlanetViewMcp.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "world-archive/schema/BlockReadError.hpp"
#include "world-body/fn/Surface.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-material/schema/MaterialInventory.hpp"

#include <limits>

namespace derivean::application {
namespace {

using TimeAction = orbit::DesktopTimeControl::Action;

[[nodiscard]] PlanetCellMcpContext makePlanetCellMcpContext(const PlanetSurfaceSessionState& session) noexcept {
    return PlanetCellMcpContext{
        .planet = session.planetState,
        .worldRunIdentifier = session.worldRunIdentifier,
        .snapshotRevision = session.snapshotRevision,
        .depthMeters = session.surfaceMap.volumeDepthMeters,
    };
}

} // namespace

McpTools buildPlanetSurfaceMcpTools(PlanetSurfaceSessionState& session) {
    return McpTools{
        .minimumStepSeconds = 1.0e-10,
        .maximumStepSeconds = std::numeric_limits<double>::max(),
        .readingsDescription =
            "The seed identifies the run and cellCount reports the grid size. "
            "On checkpoint read failure, probeError accompanies only the confirmed clocks, counters and view. "
            "The inspector, map and cell queries use that same cubed sphere. Each cell reports instantaneous "
            "incident solar irradiance (W/m²) and energy (J/m²) integrated over the last committed interval "
            "before eclipses. Energy and solarEnergyIntervalSeconds are null at initialization, "
            "on reset and after steps longer than one mean solar day measured at the start of the step. "
            "thermalBudget tracks cumulative absorbed annual-mean sunlight, emission, radiogenic heat and net input "
            "in joules from the start, including long steps. Its exact wholeJoules are signed 128-bit hexadecimal "
            "floors with a nonnegative fractionalCounts tail scaled by 2^-fractionBits. "
            "probedCell.materialProfile, probedCell.voxel and probedCell.hydrostatics use the selected cell center "
            "and map depth. The radial hydrostatic reference is omitted when no profile exists. "
            "An unavailable material profile means no inventory has been assigned at this point. "
            "Sun distance and normal irradiance are geocentric. The reference flux is at one astronomical unit. "
            "Orbit source la2004-boundary holds the nearest supported elements outside the modeled interval. "
            "For comparisons across views, use moon.earthCenteredPositionMeters in planet-fixed axes. "
            "The phase name is geocentric. The other moon readings use the current observer. "
            "The player starts at the center of the cell containing 30 degrees north, 180 degrees east. "
            "player.latitudeDegrees and longitudeDegrees follow the feet even with a map probe selected. "
            "player.lookDirectionUnit uses planet-fixed axes. yawRadians is relative to the local voxel chart. "
            "player.cellIndex follows the feet. groundCoordinates and groundCellIndex use the voxel center, which can "
            "fall "
            "across a cell boundary. player.surfaceDisplacementMeters gives the planetary cell shift. "
            "groundElevationMeters is the player's local reference for altitudeMeters. Their sum gives the feet "
            "elevation above the reference sphere. player.input reports the last committed axes. "
            "player.footVoxel is a geometric probe centered at the player’s feet in the geographic frame. "
            "player.voxelColumn gives the occupied top and optional gap at the ground voxel center in 0.125 m "
            "layers above the reference sphere. player.heightMeters and radiusMeters describe the collision body. "
            "player.targetClock sums committed automatic and game_control_player time, excluding game_step jumps. "
            "player.elapsedClock reports completed movement up to that limit. Player pose may change within "
            "one planet revision. After pausing, wait for ready and player.stopped to observe both at rest. "
            "player.failed indicates a rejected movement awaiting resume, placement or reset. "
            "acceptedTicks includes one pending tick, if any. completedTicks counts atomic publications. "
            "pendingStepProgressFraction reports completion of the pending tick (0 to 1), "
            "or null when idle. generationProgressFraction uses committed time only. "
            "Generation stops at generationEndSeconds. Live jumps are limited to one Julian year.",
        .readState =
            [&session] {
                try {
                    const PlanetSessionStage sessionStage = resolveCurrentPlanetSessionStage(session);
                    const auto probed = resolveCurrentProbedPlanetCell(session, sessionStage);
                    const auto explorerCellIndex = resolveExplorerCellIndex(session);
                    if (!probed || !explorerCellIndex) {
                        return nlohmann::json(nullptr);
                    }
                    const auto& grid = *session.planetState.grid;
                    const double ground = engine::surfaceExplorer::readSurfaceExplorerGroundElevationMeters(
                        session.explorer, grid.planetRadiusMeters, session.terrain.get());
                    auto state = buildPlanetMcpState({
                        .astronomy = session.planetState.astronomy,
                        .skyObservation = readPlanetSurfaceSky(session),
                        .confirmedClock = session.timeline.confirmedClock,
                        .reportedTargetClock = session.timeline.targetClock,
                        .benchmark = session.benchmark,
                        .probedCell = *probed,
                        .grid = *session.planetState.grid,
                        .materials = *session.planetState.materials,
                        .thermalBudget = session.planetState.thermal.budget,
                        .solarEnergyIntervalSeconds = readSolarEnergyIntervalSeconds(session.planetState),
                        .launchMode = session.launchMode,
                        .sessionStage = sessionStage,
                        .worldRunIdentifier = session.worldRunIdentifier,
                        .snapshotRevision = session.snapshotRevision,
                        .acceptedTicks = session.timeline.acceptedTicks,
                        .completedTicks = session.timeline.completedTicks,
                        .pendingStepProgressFraction = session.planetWorker->pendingStepProgressFraction(),
                        .seed = session.planetState.configuration.seed,
                        .playerCellIndex = *explorerCellIndex,
                        .playerGroundElevationMeters = ground,
                        .playerAltitudeMeters = session.explorer.altitudeMeters,
                        .runningClock = session.runningClock,
                        .computing = session.computing || session.advancing,
                        .failed = session.failed,
                    });
                    if (state.is_null()) {
                        return state;
                    }
                    const auto direction =
                        engine::surfaceExplorer::surfaceGroundDirection(session.explorer, grid.planetRadiusMeters);
                    const auto column = world::locateSurfaceCell(grid, {direction.x, direction.y, direction.z});
                    if (column >= grid.totalCellCount) {
                        return nlohmann::json(nullptr);
                    }
                    auto& player = state["player"];
                    player["groundCellIndex"] = column;
                    describePlayerControls(player, session, direction);
                    player["surfaceDisplacementMeters"] =
                        world::surfaceDisplacementMeters(*session.planetState.materials->inventory, column);
                    player["footVoxel"] = simulation::planet::describeVoxel(
                        *session.planetState.materials->inventory, session.planetState.materials->inventory->partition,
                        engine::surfaceExplorer::captureFootVoxel(session.explorer, grid, ground));
                    player["elapsedClock"] = {{"epochSeconds", session.motion.confirmed.epochSeconds},
                                              {"localSeconds", session.motion.confirmed.localSeconds}};
                    player["targetClock"] = {{"epochSeconds", session.playerTargetClock.epochSeconds},
                                             {"localSeconds", session.playerTargetClock.localSeconds}};
                    const auto camera = surfaceCameraPose(session);
                    const auto feet =
                        engine::surfaceExplorer::surfaceExplorerDirection(camera, grid.planetRadiusMeters);
                    const auto coordinates =
                        simulation::sphere::computeGeographicCoordinatesDegrees({feet.x, feet.y, feet.z});
                    const auto view = engine::surfaceExplorer::readSurfaceExplorerView(camera, grid.planetRadiusMeters);
                    const auto look = engine::surfaceExplorer::surfaceDirectionToWorld(camera, view.look);
                    player["latitudeDegrees"] = coordinates.latitudeDegrees;
                    player["longitudeDegrees"] = coordinates.longitudeDegrees;
                    player["lookDirectionUnit"] = {look.x, look.y, look.z};
                    player["stopped"] = playerStopped(session);
                    player["failed"] = session.playerMotionFailed;
                    player["yawRadians"] = engine::surfaceExplorer::surfaceChartYawRadians(camera);
                    player["pitchRadians"] = camera.pitchRadians;
                    player["chartMeters"] = {session.explorer.chartMeters.x, session.explorer.chartMeters.y};
                    state["view"] = describePlanetView(readPlanetView(session));
                    state["checkpoint"] = checkpointStatus(session);
                    return state;
                } catch (const world::BlockReadError& failure) {
                    const auto& timeline = session.timeline;
                    return nlohmann::json{
                        {"probeError", failure.what()},
                        {"worldRunIdentifier", session.worldRunIdentifier},
                        {"snapshotRevision", session.snapshotRevision},
                        {"elapsedClock",
                         {{"epochSeconds", timeline.confirmedClock.epochSeconds},
                          {"localSeconds", timeline.confirmedClock.localSeconds}}},
                        {"acceptedTicks", timeline.acceptedTicks},
                        {"completedTicks", timeline.completedTicks},
                        {"running", session.runningClock},
                        {"status", session.failed                           ? "failed"
                                   : session.computing || session.advancing ? "computing"
                                                                            : "ready"},
                        {"pendingStepProgressFraction", session.planetWorker->pendingStepProgressFraction()},
                        {"view", describePlanetView(readPlanetView(session))},
                        {"checkpoint", checkpointStatus(session)}};
                }
            },
        .setView =
            [&session](const nlohmann::json& arguments) {
                return setPlanetViewMcp(session, arguments);
            },
        .step =
            [&session](double durationSeconds) {
                return requestPlanetAdvance(session, durationSeconds);
            },
        .saveCheckpoint =
            [&session](const nlohmann::json& arguments) {
                return requestCheckpoint(session, arguments);
            },
        .visitSurface =
            [&session](const nlohmann::json& arguments) {
                return visitSurfaceMcp(session, arguments);
            },
        .controlPlayer =
            [&session](const nlohmann::json& arguments) {
                return controlPlayerMcp(session, arguments);
            },
        .setRunning = [&session](bool running) -> const char* {
            if (running && session.steppingPlayer) {
                return "Wait for the current player step to finish.";
            }
            applyPlanetTimeControl(session, {running ? TimeAction::Live : TimeAction::Pause});
            return nullptr;
        },
        .reset = [&session](const nlohmann::json& arguments) -> const char* {
            auto configuration = session.planetState.configuration;
            for (const auto& [key, value] : arguments.items()) {
                if (key == "seed" && value.is_string()) {
                    const auto seed = parsePlanetInput(value.get_ref<const std::string&>());
                    if (!seed) {
                        return "Expected an unsigned 64-bit seed.";
                    }
                    configuration.seed = *seed;
                } else {
                    return "Supply only an optional decimal string seed.";
                }
            }
            return resetPlanetToOrigin(session, configuration, false) ? nullptr : "Failed to initialize the planet.";
        },
        .findPlanetEvents =
            [&session](double minimumMeters, auto kind) {
                return readPlanetEventsMcp(session.planetEvents, session.planetState.configuration.seed,
                                           session.worldRunIdentifier, session.snapshotRevision,
                                           session.timeline.confirmedClock, minimumMeters, kind);
            },
        .readPlanetCell =
            [&session](const PlanetCellLookupRequest& lookup) {
                return readPlanetCellMcp(makePlanetCellMcpContext(session), lookup);
            },
        .queryPlanetCells =
            [&session](const PlanetCellQueryRequest& request) {
                return queryPlanetCellsMcp(makePlanetCellMcpContext(session), request);
            },
    };
}

} // namespace derivean::application
