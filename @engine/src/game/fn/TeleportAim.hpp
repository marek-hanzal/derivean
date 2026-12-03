#pragma once

#include "game/type/Game.hpp"
#include "geometry/type/Vec3.hpp"

#include <optional>

namespace derivean {

struct AimDestination {
    bool recenter{};
    geometry::Vec3 sphereDir{};
    Position localFeet{};
};

// Resolves a Shift+Click raycast teleport along the player's view ray:
// 1. Exact Jolt voxel collider hit within 120 m (supports caves, overhangs, tunnels, and player edits).
// 2. Curved-Earth analytical terrain raymarch up to 60 km (matching the renderer's horizon drop pixel-for-pixel).
std::optional<AimDestination> resolveAimTeleport(const Game& game, Position direction);

} // namespace derivean
