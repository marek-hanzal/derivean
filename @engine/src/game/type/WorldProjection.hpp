#pragma once

#include "game/type/Game.hpp"

namespace derivean {

void streamColliders(Game& game);
void flushEdits(Game& game);
void markTerrainChanged(Game& game, std::span<const Cell> changed);
void projectScene(Game& game, Frame& frame);
void projectSky(Game& game, Frame& frame, std::optional<double> ground, bool recentered,
                const sim::SphereTerrainColumn* groundColumn = nullptr);

} // namespace derivean
