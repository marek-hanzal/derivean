#include "planet-surface/fn/BuildPlanetSurfaceMcpTools.hpp"

#include "orbit/time/schema/DesktopTimeControl.hpp"
#include "planet-cell-mcp/fn/QueryPlanetCellsMcp.hpp"
#include "planet-cell-mcp/fn/ReadPlanetCellMcp.hpp"
#include "planet-event-mcp/fn/ReadPlanetEventsMcp.hpp"
#include "planet-session/fn/PlanetInputs.hpp"
#include "planet-session/fn/ReadIncidentSolarEnergy.hpp"
#include "planet-surface-input/fn/QueuePlanetSurfaceMotion.hpp"
#include "planet-surface-mcp/fn/BuildPlanetMcpState.hpp"
#include "planet-surface/fn/AdvancePlanetSurfaceTimeline.hpp"
#include "planet-surface/fn/PublishPlanetSurfaceFrame.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"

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
    };
}

} // namespace

McpTools buildPlanetSurfaceMcpTools(PlanetSurfaceSessionState& session) {
    return McpTools{
        .minimumStepSeconds = 1.0e-6,
        .maximumStepSeconds = std::numeric_limits<double>::max(),
        .readingsDescription =
            "Read the last committed planet snapshot. Seed and cellCount identify the selected inputs. "
            "The inspector, map and cell queries use that same Voronoi grid. Each cell reports instantaneous "
            "incident solar irradiance (W/m²) and energy (J/m²) integrated over the last committed interval "
            "before atmosphere or eclipses. Energy and solarEnergyIntervalSeconds are null at initialization, "
            "on reset and after steps longer than one mean solar day measured at the start of the step. "
            "preImpact is immutable history at first contact. The two bodies supply the initial elements. "
            "Mechanical energy includes both self energies and relative orbital energy. Mantle internal energies "
            "use the dunite reference. impact records the merger budget. Core energy gain is known only as "
            "an increment. Each portion receives inherited specific enthalpy plus its own impact heating. "
            "liquidCore, magmaOcean and atmosphere report current elementMassesKilograms. The probe reports local "
            "silicate composition. Column temperature and melt fraction are mass-weighted over depth. "
            "magmaOcean includes silicate mass, enthalpy and mass-weighted mean potential "
            "temperature. upperLayerBuoyancyMetersPerSecondSquared is positive outward at "
            "magmaOcean.upperLayerDepthMeters. "
            "game_get_planet_cell returns interiorLayers and atmosphereColumn for the selected column. "
            "liquidCore is shared by the whole planet. Its temperature and pressure refer to its outer boundary. "
            "Atmospheric partial pressures are in Pa. Equilibration temperature and the "
            "log10 oxygen fugacity offset from iron-wüstite describe the initial partition. "
            "The mantle circulates in 3D. mixingClock is the committed sample time. "
            "mantleStepStartClock marks the start of the current physical substep. "
            "Inner faces report signed outward flow separately from the two-way eddy exchange and its enthalpy flux. "
            "impactHeatingJoules remains the original local deposit. Surface cooling, relief evolution and "
            "tectonics have no model yet. "
            "Sun distance and normal irradiance are geocentric. The reference flux is at one astronomical unit. "
            "Orbit source la2004-boundary holds the nearest supported elements outside the modeled interval. "
            "For comparisons across views, use moon.earthCenteredPositionMeters in planet-fixed axes. "
            "The phase name is geocentric. The other moon readings use the current observer. "
            "player.targetClock sums committed automatic intervals since landing, excluding manual jumps. "
            "player.elapsedClock reports completed movement up to that limit. Player pose may change within "
            "one planet revision. After pausing, wait for ready and player.stopped to observe both at rest. "
            "player.failed indicates a rejected movement awaiting resume, placement or reset. "
            "acceptedTicks includes one pending tick, if any. completedTicks counts atomic publications. "
            "pendingStepProgressFraction is the solved share of that tick on a logarithmic time scale (0 to 1), "
            "or null when idle. generationProgressFraction uses committed time only. "
            "Generation stops at generationEndSeconds. Live jumps are limited to one Julian year.",
        .readState =
            [&session] {
                const PlanetSessionStage sessionStage = resolveCurrentPlanetSessionStage(session);
                const auto probed = resolveCurrentProbedPlanetCell(session, sessionStage);
                const std::size_t explorerCellIndex = resolveExplorerCellIndex(session);
                auto state = buildPlanetMcpState({
                    .astronomy = session.planetState.astronomy,
                    .skyObservation = readPlanetSurfaceSky(session),
                    .confirmedClock = session.timeline.confirmedClock,
                    .reportedTargetClock = session.timeline.targetClock,
                    .benchmark = session.benchmark,
                    .probedCell = probed,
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
                    .playerCellIndex = explorerCellIndex,
                    .playerGroundElevationMeters = engine::surfaceExplorer::readSurfaceExplorerGroundElevationMeters(
                        session.explorer, session.planetState.grid->planetRadiusMeters, session.terrain.get()),
                    .playerAltitudeMeters = session.explorer.altitudeMeters,
                    .runningClock = session.runningClock,
                    .computing = session.computing || session.advancing,
                    .failed = session.failed,
                });
                auto& player = state["player"];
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
                return state;
            },
        .setView =
            [&session](const nlohmann::json& arguments) {
                return setPlanetViewMcp(session, arguments);
            },
        .step =
            [&session](double durationSeconds) {
                return requestPlanetAdvance(session, durationSeconds);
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
                } else if (key == "cellCount" && value.is_number_unsigned()) {
                    const auto level = subdivisionForCellCount(value.get<std::uint64_t>());
                    if (!level) {
                        return "Expected 2562 or 10242 cells.";
                    }
                    configuration.subdivisionLevel = *level;
                } else {
                    return "Supply an optional decimal string seed and integer cellCount.";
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
