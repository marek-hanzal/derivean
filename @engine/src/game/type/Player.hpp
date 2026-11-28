#pragma once

#include "game/type/Game.hpp"

namespace derivean {

struct Footing {
    std::optional<double> ground;
    std::optional<double> water;
    sim::SphereTerrainColumn column{};
    bool hasColumn{};
};

struct SphereStart {
    sim::TangentAnchor anchor;
    Position feet;
};

Footing footingAt(Game& game, Position point);
PlayerMove playerMove(const Game& game, const Command& command, double scale, const Footing& footing);
bool awaitsGround(const Game& game);
void resolveOverlap(Game& game);
SphereStart findSphereStart(const sim::SphereWorld& sphere, const std::optional<std::array<double, 2>>& wish,
                            double floorMeters = sim::WorldFloor);

} // namespace derivean
