#pragma once

#include "game/type/Game.hpp"

namespace derivean {

void advanceTerrainGrains(Game& game, Frame& frame, double dt, double lowestMoving);
void retryTerrainSupport(Game& game, Frame& frame);
void resolveTerrainRemovals(Game& game, Frame& frame, std::vector<Cell>& changed, size_t firstRemoval);
bool triggerSeismicRockfall(Game& game, Frame& frame, double pgaG);
void editTerrain(Game& game, Frame& frame, const RayHit& hit, const Command& command);
void spawnDebrisPiece(Game& game, Frame& frame, const VoxelPiece& piece);
void spawnDebrisPiece(Game& game, Frame& frame, const VoxelPiece& piece,
                      Pose pose, Position linearVel, Position angularVel);

} // namespace derivean
