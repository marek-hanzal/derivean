#pragma once

#include "fault-history/schema/FaultState.hpp"
#include "magma-contact/schema/MagmaContact.hpp"
#include "mantle-transport/schema/MantleNetwork.hpp"
#include "mantle-transport/schema/MantleWorkspace.hpp"
#include "terrain-publication/fn/PublishTerrain.hpp"
#include "thermal-evolution/schema/SilicateColumnState.hpp"
#include "world-terrain/fn/TerrainColumn.hpp"

#include <span>

namespace derivean::simulation::planet {

// Extraction can only add to the upper layer. Where an opening profile
// was clipped at its base, that extra thickness can deepen the channel.
// Even a neighbouring roof without a feeder can lose its seats in this step.
[[nodiscard]] inline bool settleMagma(const world::WorldGrid& grid, const SilicateColumnState& columns,
                                      const FaultState& faults, const MantleNetwork& network,
                                      MantleWorkspace& workspace, std::span<const MagmaContact> beforeTransfer) {
    auto& magma = workspace.magma;
    bool refit = false;
    for (const auto& contact : beforeTransfer) {
        if (contact.markerIndex >= faults.markers.size() || !(contact.hostThicknessMeters > 0.)) {
            return false;
        }
        if (!magma.lava.empty() && contact.hostThicknessMeters < faults.markers[contact.markerIndex].depthMeters) {
            refit = true;
        }
    }
    if (magma.outlets.empty() && !refit) {
        return true;
    }
    LavaFoundation foundation{magma.lava, network.densityKilogramsPerCubicMeter};
    if (refit) {
        foundation.moving = magma.lava;
        foundation.strength = workspace.faults.strength;
        foundation.gravityMetersPerSecondSquared = network.gravityMetersPerSecondSquared;
    }
    const auto terrain =
        reconstructTerrain(grid, columns.heightMeters, columns.basalDisplacementsMeters, faults, foundation);
    if (!terrain || !*terrain) {
        return false;
    }
    // A transfer changes both radial faces. Keep the delivery ray fixed
    // and seat each available portion on the final exposed interface.
    for (auto& outlet : magma.outlets) {
        outlet.heightMeters = world::terrainColumn(**terrain, outlet.direction).surfaceHeightMeters;
    }
    return true;
}

} // namespace derivean::simulation::planet
