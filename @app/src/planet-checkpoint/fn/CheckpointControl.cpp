#include "planet-checkpoint/fn/CheckpointControl.hpp"
#include "planet-checkpoint/fn/PlanetCheckpoint.hpp"
#include "planet-surface/schema/PlanetSurfaceSessionState.hpp"
#include "world-archive/fn/InventoryCheckpoint.hpp"

namespace derivean::application {

const char* requestCheckpoint(PlanetSurfaceSessionState& session, const nlohmann::json& arguments) {
    auto& write = session.checkpoint;
    if (write.options.save.empty()) {
        return "Specify --save-checkpoint PATH when launching the game.";
    }
    if (write.pending.valid()) {
        return "Checkpoint write in progress.";
    }
    if (arguments.size() != 2 || !arguments.contains("worldRunIdentifier") || !arguments.contains("snapshotRevision") ||
        !arguments.at("worldRunIdentifier").is_number_unsigned() ||
        !arguments.at("snapshotRevision").is_number_unsigned() ||
        arguments.at("worldRunIdentifier") != session.worldRunIdentifier ||
        arguments.at("snapshotRevision") != session.snapshotRevision) {
        return "Supply the confirmed worldRunIdentifier and snapshotRevision.";
    }
    if (session.runningClock || session.computing || session.advancing || session.queuedJump) {
        return "Pause and wait for the pending planet tick.";
    }
    try {
        write.pending = std::async(std::launch::async, [options = write.options, planet = session.planetState,
                                                        revision = session.snapshotRevision,
                                                        ticks = session.timeline.completedTicks] {
            auto stored = std::make_shared<simulation::planet::PlanetMaterials>(*planet.materials);
            stored->inventory =
                simulation::planet::saveCheckpoint(options.save, planet, revision, ticks, options.residentBlocks);
            return std::shared_ptr<const simulation::planet::PlanetMaterials>(std::move(stored));
        });
    } catch (const std::exception&) {
        return "Cannot start checkpoint writer.";
    }
    write.run = session.worldRunIdentifier;
    write.revision = session.snapshotRevision;
    write.error.clear();
    return nullptr;
}

void pollCheckpoint(PlanetSurfaceSessionState& session, bool wait) {
    auto& write = session.checkpoint;
    if (!write.pending.valid() ||
        (!wait && write.pending.wait_for(std::chrono::seconds(0)) != std::future_status::ready)) {
        return;
    }
    try {
        auto stored = write.pending.get();
        // Keep both the worker input identity and any newer revision intact.
        if (!session.runningClock && !session.computing && !session.advancing && !session.queuedJump &&
            write.run == session.worldRunIdentifier && write.revision == session.snapshotRevision) {
            session.planetState.materials = std::move(stored);
            session.surfaceMap.materials = session.planetState.materials;
            session.surfaceMap.inventory = session.planetState.materials->inventory;
        }
    } catch (const std::exception& failure) {
        write.error = failure.what();
        std::fprintf(stderr, "[checkpoint] %s\n", failure.what());
    }
}

nlohmann::json checkpointStatus(const PlanetSurfaceSessionState& session) {
    const auto& write = session.checkpoint;
    const auto blocks = world::blockResidency(*session.planetState.materials->inventory);
    return {{"canSave", !write.options.save.empty()},
            {"writing", write.pending.valid()},
            {"worldRunIdentifier", write.run},
            {"snapshotRevision", write.revision},
            {"error", write.error},
            {"storedBlocks", blocks.stored},
            {"cachedBlocks", blocks.cached},
            {"residentLimit", blocks.capacity},
            {"memoryOnlyBlocks", blocks.modified},
            {"blockReads", blocks.reads},
            {"evictions", blocks.evictions}};
}
} // namespace derivean::application
