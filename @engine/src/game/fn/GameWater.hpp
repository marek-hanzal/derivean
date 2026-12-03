#pragma once

namespace derivean::terrain {
struct TerrainColumn;
}

namespace derivean {

struct Game;
struct Frame;

void prepareWater(Game& game, Frame& frame, const terrain::TerrainColumn& column);
void projectWaterState(const Game& game, Frame& frame);

} // namespace derivean
