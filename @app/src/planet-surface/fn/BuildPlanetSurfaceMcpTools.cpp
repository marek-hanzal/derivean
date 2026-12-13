#include "planet-surface/fn/BuildPlanetSurfaceMcpTools.hpp"
#include "world-archive/schema/BlockReadError.hpp"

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
#include "planet-surface-mcp/fn/MaterialActionMcp.hpp"
#include "planet-surface/fn/AdvancePlanetSurfaceTimeline.hpp"
#include "planet-surface/fn/PublishPlanetSurfaceFrame.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/fn/SurfaceVoxel.hpp"

#include "planet-view-mcp/fn/PlanetViewMcp.hpp"
#include "planet-view/fn/PlanetView.hpp"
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
        .surfaceMap = &session.surfaceMap,
    };
}

} // namespace

McpTools buildPlanetSurfaceMcpTools(PlanetSurfaceSessionState& session) {
    constexpr double minimumStepSeconds = 1.0e-10;
    return McpTools{
        .minimumStepSeconds = minimumStepSeconds,
        .maximumStepSeconds = std::numeric_limits<double>::max(),
        .readingsDescription =
            "Read the last committed planet snapshot. The seed selects the history and cellCount reports the grid "
            "size. "
            "On checkpoint read failure, probeError accompanies only the confirmed clocks, counters and view. "
            "The inspector, map and cell queries use that same cubed sphere. Each cell reports instantaneous "
            "incident solar irradiance (W/m²) and energy (J/m²) integrated over the last committed interval "
            "before atmosphere or eclipses. Energy and solarEnergyIntervalSeconds are null at initialization, "
            "on reset and after steps longer than one mean solar day measured at the start of the step. "
            "preImpact is immutable history at first contact. The two bodies supply the initial elements. "
            "Mechanical energy includes both self energies and relative orbital energy. Pre-impact mantle internal "
            "energies "
            "use the dunite reference. impact records the merger budget. Core energy gain is known only as "
            "an increment. The top portion exchanges mass and energy with its gas column after impact heating. "
            "liquidCore, magmaOcean and atmosphere report current elementMassesKilograms. probedCell.materialProfile "
            "reports the depth sample, exact balances and pending remainders outside stock. "
            "advectedMassFraction is the fraction of the containing cell's mass that entered through a face. "
            "Column temperature and melt fraction are mass-weighted over depth. "
            "magmaOcean includes silicate mass, internal energy and mass-weighted mean potential "
            "temperature. upperLayerBuoyancyMetersPerSecondSquared is positive outward in the moving top layer. "
            "magmaOcean.upperLayerDepthMeters is its original sample depth. "
            "probedCell.surfaceDisplacementMeters is signed outward from the reference sphere. "
            "game_get_planet_cell returns interiorLayers and atmosphereColumn for the selected column. "
            "liquidCore is shared by the whole planet. Its temperature and pressure refer to its outer boundary. "
            "probedCell.atmosphereColumn measures the year-zero contact. Atmospheric mean pressure in Pa "
            "includes area-weighted partialPressuresPascals plus the dry vaporPressurePascals. "
            "Equilibration temperature and the "
            "log10 oxygen fugacity offset from iron-wüstite describe the initial partition. "
            "Columns report confirmed material inventories. materialTransfers lists external exchanges. "
            "Local pressure, its anomaly relative to the shell, bulk density and flow speed sample the probe centre. "
            "impactHeatingJoules reconstructs heating before gas exchange only for the initial state. "
            "Surface cooling, relief evolution and "
            "tectonics have no model yet. "
            "Sun distance and normal irradiance are geocentric. The reference flux is at one astronomical unit. "
            "Orbit source la2004-boundary holds the nearest supported elements outside the modeled interval. "
            "For comparisons across views, use moon.earthCenteredPositionMeters in planet-fixed axes. "
            "The phase name is geocentric. The other moon readings use the current observer. "
            "player.footVoxel is a geometric probe centered at the player’s feet in the geographic frame. "
            "player.targetClock sums committed automatic intervals since landing, excluding manual jumps. "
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
                    auto& player = state["player"];
                    player["footVoxel"] = simulation::planet::describeVoxel(
                        *session.planetState.materials->inventory, session.planetState.materials->inventory->partition,
                        engine::surfaceExplorer::captureFootVoxel(session.explorer, grid, ground));
                    player["elapsedClock"] = {{"epochSeconds", session.motion.confirmed.epochSeconds},
                                              {"localSeconds", session.motion.confirmed.localSeconds}};
                    player["targetClock"] = {{"epochSeconds", session.playerTargetClock.epochSeconds},
                                             {"localSeconds", session.playerTargetClock.localSeconds}};
                    const auto camera = surfaceCameraPose(session);
                    player["stopped"] = playerStopped(session);
                    player["failed"] = session.playerMotionFailed;
                    player["yawRadians"] = camera.yawRadians;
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
        .materialAction =
            [&session](const nlohmann::json& arguments, bool coarsen) {
                return materialActionMcp(session, arguments, minimumStepSeconds, coarsen);
            },
        .saveCheckpoint =
            [&session](const nlohmann::json& arguments) {
                return requestCheckpoint(session, arguments);
            },
        .setRunning = [&session](bool running) -> const char* {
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
