#pragma once

#include "planet-probe/fn/ReadMaterialTransfer.hpp"
#include "planet-surface-input/fn/PlayerClock.hpp"
#include "planet-surface/fn/AdvancePlanetSurfaceTimeline.hpp"

namespace derivean::application {

[[nodiscard]] inline const char* materialActionMcp(PlanetSurfaceSessionState& session, const nlohmann::json& arguments,
                                                   double minimumStepSeconds, bool coarsen) {
    if (arguments.size() != 4 || !arguments.contains("worldRunIdentifier") || !arguments.contains("snapshotRevision") ||
        !arguments.contains("durationSeconds") || !arguments.contains(coarsen ? "volume" : "transfer") ||
        !arguments.at("worldRunIdentifier").is_number_unsigned() ||
        !arguments.at("snapshotRevision").is_number_unsigned() || !arguments.at("durationSeconds").is_number()) {
        return "Supply integer worldRunIdentifier and snapshotRevision, numeric durationSeconds and the action "
               "payload.";
    }
    const double duration = arguments.at("durationSeconds").get<double>();
    if (!std::isfinite(duration) || duration < minimumStepSeconds) {
        return "Duration is outside the advertised range.";
    }
    if (session.runningClock || session.computing || session.advancing || session.queuedJump ||
        !playerStopped(session) || session.playerMotionFailed) {
        return "Pause and wait for an idle planet and a stopped player before a material action.";
    }
    if (arguments.at("worldRunIdentifier").get<std::uint64_t>() != session.worldRunIdentifier ||
        arguments.at("snapshotRevision").get<std::uint64_t>() != session.snapshotRevision) {
        return "Stale request. Read the confirmed snapshot before retrying.";
    }
    if (coarsen) {
        const auto action =
            simulation::planet::readVolumeCoarsening(arguments.at("volume"), session.planetState.grid->totalCellCount);
        if (!action) {
            return "Supply volume with cellIndex and depthMeters.";
        }
        return requestPlanetAdvance(session, duration, action);
    }
    const auto transfer =
        simulation::planet::readMaterialTransfer(arguments.at("transfer"), session.planetState.grid->totalCellCount);
    if (!transfer) {
        return "Supply first and second voxel sites including valid cellIndex and depthMeters.";
    }
    return requestPlanetAdvance(session, duration, transfer);
}

} // namespace derivean::application
