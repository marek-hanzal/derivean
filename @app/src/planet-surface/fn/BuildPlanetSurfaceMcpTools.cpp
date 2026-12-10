#include "planet-surface/fn/BuildPlanetSurfaceMcpTools.hpp"

#include "orbit/time/type/DesktopTimeControl.hpp"
#include "planet-cell-mcp/fn/QueryPlanetCellsMcp.hpp"
#include "planet-cell-mcp/fn/ReadPlanetCellMcp.hpp"
#include "planet-event-mcp/fn/ReadPlanetEventsMcp.hpp"
#include "planet-generation-inspector/fn/BuildSecularThermalDiagnosticsReading.hpp"
#include "planet-surface-mcp/fn/BuildPlanetMcpState.hpp"
#include "planet-surface/fn/AdvancePlanetSurfaceTimeline.hpp"
#include "planet-surface/fn/PublishPlanetSurfaceFrame.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"

#include <limits>

namespace derivean::application {
namespace {

using TimeAction = orbit::DesktopTimeControl::Action;
constexpr double planetSurfaceRadiusMeters = simulation::postImpact::surfaceRadiusMeters;

[[nodiscard]] PlanetCellMcpContext makePlanetCellMcpContext(const PlanetSurfaceSessionState& session) noexcept {
    return PlanetCellMcpContext{
        .secularThermalState = session.secularThermalState,
        .impactSeed = session.activeImpactSeed,
        .worldRunIdentifier = session.worldRunIdentifier,
        .snapshotRevision = session.snapshotRevision,
        .observedClock = session.confirmedClock,
    };
}

} // namespace

McpTools buildPlanetSurfaceMcpTools(PlanetSurfaceSessionState& session) {
    return McpTools{
        .minimumStepSeconds = 1.0e-6,
        .maximumStepSeconds = std::numeric_limits<double>::max(),
        .readingsDescription =
            "The planet reports failed if the cooling worker rejects a step. Planet radiated and absorbed joules are "
            "cumulative since impact. "
            "The temperature extremes cover the planet's regions. Player ground elevation is measured from the "
            "reference sphere, "
            "and player altitude from the local ground. Each lid contact reports its shear bands and the signed voxel "
            "step. "
            "Lid support work and energy are in joules across the whole rim. Lid transport reports the balanced "
            "substrate "
            "volume and mass exchange and the translated occupied columns after the rim closes. Melt cooling reads the "
            "accepted planetary pressure, cover displacement and energy accounts. Regional 42-cell conservationLedger "
            "and independent 2,562-cell secularThermal deep-interior balance (no cross-model energy transfer), "
            "geological eon, probed cell, session stage, worldRunIdentifier, snapshotRevision, and wall-time benchmark "
            "metrics are exposed on every state poll. Use game_get_planet_cell and game_query_planet_cells to inspect "
            "individual authoritative 2,562-cell secular states, neighbors, and area-weighted distributions on the "
            "same confirmed snapshot. "
            "Generation stops at generationEndSeconds. Live fast-forward publishes intermediate samples and has a "
            "lower maximumAdvanceSeconds.",
        .readState =
            [&session] {
                const auto& reportedTarget = session.advancing   ? session.targetClock
                                             : session.computing ? session.requestedClock
                                                                 : session.confirmedClock;
                const PlanetSessionStage sessionStage = resolveCurrentPlanetSessionStage(session);
                const auto probed = resolveCurrentProbedPlanetCell(session, sessionStage);
                const auto secularReading =
                    buildSecularThermalDiagnosticsReading(session.secularThermalState, probed.unitDirection);
                return buildPlanetMcpState({
                    .coolingReadings = session.coolingReadings,
                    .regionalRelief = *session.terrain.regions,
                    .conservationLedger = session.conservationLedger,
                    .astronomy = session.astronomy,
                    .skyObservation = readPlanetSurfaceSky(session),
                    .confirmedClock = session.confirmedClock,
                    .reportedTargetClock = reportedTarget,
                    .benchmark = session.benchmark,
                    .probedCell = probed,
                    .secularThermal = &secularReading,
                    .launchMode = session.launchMode,
                    .sessionStage = sessionStage,
                    .worldRunIdentifier = session.worldRunIdentifier,
                    .snapshotRevision = session.snapshotRevision,
                    .activeImpactSeed = session.activeImpactSeed,
                    .playerRegionIndex = resolveExplorerRegionIndex(session),
                    .playerGroundElevationMeters = engine::surfaceExplorer::readSurfaceExplorerGroundElevationMeters(
                        session.explorer, planetSurfaceRadiusMeters, &session.terrain),
                    .playerAltitudeMeters = session.explorer.altitudeMeters,
                    .radiusMeters = planetSurfaceRadiusMeters,
                    .runningClock = session.runningClock,
                    .computing = session.computing || session.advancing,
                    .failed = session.failed,
                });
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
                applyPlanetTimeControl(session, {TimeAction::Reset});
            },
        .findPlanetEvents =
            [&session](double minimumMeters, auto kind) {
                return readPlanetEventsMcp(session.planetEvents, session.activeImpactSeed, session.worldRunIdentifier,
                                           session.snapshotRevision, session.confirmedClock, minimumMeters, kind);
            },
        .applyCoveredMelt =
            [&session](double massFraction, double releaseFraction) {
                return applyPlanetCoveredMelt(session, massFraction, releaseFraction);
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
