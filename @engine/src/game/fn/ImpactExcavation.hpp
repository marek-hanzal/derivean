#pragma once

#include "game/type/Game.hpp"
#include "impacts/type/Impacts.hpp"

#include <optional>

namespace derivean {

struct LocalImpactOutcome {
    bool struck{};
    int excavatedVoxels{};
    int rimVoxels{};
    int ejectaGrains{};
    int ejectaBoulders{};
    int meteoriteVoxels{};
    int meltVoxels{};
};

// Excavates a directional oblique crater/gouge in loaded local voxels, piles an asymmetric ejecta rim,
// launches ballistic airborne sand grains (wind-drifted in stepSand) and Jolt rigid-body boulders,
// and arrests surviving meteorite core voxels (or shock-melted magma floor at hypervelocity).
LocalImpactOutcome applyLocalImpactStrike(Game& game, Frame& frame, const impacts::ImpactEvent& ev,
                                          std::optional<Position> overrideLocalPos = std::nullopt);

// Applies any freshly occurred nearby surface impact events in `game.nature.sphere.activeImpacts`
// once per event id (deduplicated in `game.excavatedImpactStrikes`).
bool applyPendingImpactStrikes(Game& game, Frame& frame);

} // namespace derivean
