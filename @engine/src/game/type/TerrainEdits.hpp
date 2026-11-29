#pragma once

#include "game/type/Game.hpp"

namespace derivean {

void editTerrain(Game& game, Frame& frame, const RayHit& hit, const Command& command);
void spawnDebrisPiece(Game& game, Frame& frame, const VoxelPiece& piece);

} // namespace derivean
