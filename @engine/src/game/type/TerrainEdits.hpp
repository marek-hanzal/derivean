#pragma once

#include "game/type/Game.hpp"

namespace derivean {

void advanceTerrainGrains(Game& game, Frame& frame, double dt, double lowestMoving);
void advanceHydraulicScour(Game& game, Frame& frame, double dt);
void retryTerrainSupport(Game& game, Frame& frame);
void editTerrain(Game& game, Frame& frame, const RayHit& hit, const Command& command);
void spawnDebrisPiece(Game& game, Frame& frame, const VoxelPiece& piece);
void spawnDebrisPiece(Game& game, Frame& frame, const VoxelPiece& piece,
                      Pose pose, Position linearVel, Position angularVel);

} // namespace derivean
