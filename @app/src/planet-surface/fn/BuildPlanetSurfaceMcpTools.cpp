#include "planet-surface/fn/BuildPlanetSurfaceMcpTools.hpp"

#include "orbit/time/schema/DesktopTimeControl.hpp"
#include "planet-cell-mcp/fn/QueryPlanetCellsMcp.hpp"
#include "planet-cell-mcp/fn/ReadPlanetCellMcp.hpp"
#include "planet-event-mcp/fn/ReadPlanetEventsMcp.hpp"
#include "planet-generation-inspector/fn/BuildSecularThermalDiagnosticsReading.hpp"
#include "planet-surface-mcp/fn/BuildPlanetMcpState.hpp"
#include "planet-surface/fn/AdvancePlanetSurfaceTimeline.hpp"
#include "planet-surface/fn/PublishPlanetSurfaceFrame.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"

#include "planet-view-mcp/fn/PlanetViewMcp.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include <limits>

namespace derivean::application {
namespace {

using TimeAction = orbit::DesktopTimeControl::Action;
constexpr double planetSurfaceRadiusMeters = simulation::secularThermal::planetReferenceRadiusMeters;

[[nodiscard]] PlanetCellMcpContext makePlanetCellMcpContext(const PlanetSurfaceSessionState& session) noexcept {
    return PlanetCellMcpContext{
        .secularThermalState = session.secularThermalState,
        .impactSeed = session.activeImpactSeed,
        .worldRunIdentifier = session.worldRunIdentifier,
        .snapshotRevision = session.snapshotRevision,
        .observedClock = session.timeline.confirmedClock,
    };
}

} // namespace

McpTools buildPlanetSurfaceMcpTools(PlanetSurfaceSessionState& session) {
    return McpTools{
        .minimumStepSeconds = 1.0e-6,
        .maximumStepSeconds = std::numeric_limits<double>::max(),
        .readingsDescription =
            "The planet reports failed if the simulation worker rejects a step. All planetary thermodynamics, mantle "
            "convection, tectonic plates, crustal composition/thickness/age evolution, planetary Airy+Pratt isostasy "
            "and hypsometry, surface temperatures, and energy/silicate-mass conservation balances come from the single "
            "authoritative 2,562-cell secularThermal simulation state. Player ground elevation is measured from the "
            "reference sphere, and player altitude from the local ground. Geological eon, probed cell, player state, "
            "session stage, worldRunIdentifier, snapshotRevision, and wall-time benchmark metrics are exposed on every "
            "state poll. Use game_get_planet_cell and game_query_planet_cells to inspect individual authoritative "
            "2,562-cell states, neighbors, and area-weighted distributions on the same confirmed snapshot. Generation "
            "stops at generationEndSeconds. Live fast-forward has a lower maximumAdvanceSeconds. "
            "acceptedTicks includes one pending tick, if any. completedTicks counts atomic publications. "
            "A failed tick restores the confirmed counters, clock and physical state.",
        .readState =
            [&session] {
                const PlanetSessionStage sessionStage = resolveCurrentPlanetSessionStage(session);
                const auto probed = resolveCurrentProbedPlanetCell(session, sessionStage);
                const auto secularReading =
                    buildSecularThermalDiagnosticsReading(session.secularThermalState, probed.unitDirection);
                const std::size_t explorerCellIndex = resolveExplorerCellIndex(session);
                const bool hasCell = explorerCellIndex < session.secularThermalState.cells.size();
                const double playerTemperature =
                    hasCell ? session.secularThermalState.cells[explorerCellIndex].surfaceTemperatureKelvin : 0.0;
                const double playerLithosphere =
                    hasCell ? session.secularThermalState.cells[explorerCellIndex].thermalLithosphereThicknessMeters
                            : 0.0;
                auto state = buildPlanetMcpState({
                    .astronomy = session.astronomy,
                    .skyObservation = readPlanetSurfaceSky(session),
                    .confirmedClock = session.timeline.confirmedClock,
                    .reportedTargetClock = session.timeline.targetClock,
                    .benchmark = session.benchmark,
                    .probedCell = probed,
                    .secularThermal = &secularReading,
                    .launchMode = session.launchMode,
                    .sessionStage = sessionStage,
                    .worldRunIdentifier = session.worldRunIdentifier,
                    .snapshotRevision = session.snapshotRevision,
                    .acceptedTicks = session.timeline.acceptedTicks,
                    .completedTicks = session.timeline.completedTicks,
                    .activeImpactSeed = session.activeImpactSeed,
                    .playerCellIndex = explorerCellIndex,
                    .playerSurfaceTemperatureKelvin = playerTemperature,
                    .playerLithosphereThicknessMeters = playerLithosphere,
                    .playerGroundElevationMeters = engine::surfaceExplorer::readSurfaceExplorerGroundElevationMeters(
                        session.explorer, planetSurfaceRadiusMeters, &session.terrain),
                    .playerAltitudeMeters = session.explorer.altitudeMeters,
                    .runningClock = session.runningClock,
                    .computing = session.computing || session.advancing,
                    .failed = session.failed,
                });
                state["view"] = describePlanetView(readPlanetView(session.navigation, session.inspector->visible()));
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
        .reset =
            [&session] {
                resetPlanetToOrigin(session, true, false);
            },
        .findPlanetEvents =
            [&session](double minimumMeters, auto kind) {
                return readPlanetEventsMcp(session.planetEvents, session.activeImpactSeed, session.worldRunIdentifier,
                                           session.snapshotRevision, session.timeline.confirmedClock, minimumMeters,
                                           kind);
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
