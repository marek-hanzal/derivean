#pragma once

namespace derivean::sim {
struct SphereTerrainColumn;
}

namespace derivean {

struct Game;
struct Frame;

void prepareWater(Game& game, Frame& frame, const sim::SphereTerrainColumn& column);
void projectWaterState(const Game& game, Frame& frame);

} // namespace derivean
