#pragma once

#include "game/type/Game.hpp"

namespace derivean {

struct Footing {
    geometry::Vec3 tsunamiVelocity; // local ENU, m/s
    std::optional<double> ground;
    std::optional<double> water;
    bool overOcean{};
    bool overMarinePool{};
    bool overRiver{};
    double freshwaterIceCover{};
    double freshwaterIceThicknessM{};
    bool walkableIce{};
    sim::SphereTerrainColumn column{};
};

struct SphereStart {
    geometry::TangentAnchor anchor;
    Position feet;
};

sim::SphereTerrainColumn footingColumnAt(Game& game, Position point);
Footing footingAt(Game& game, Position point, const sim::SphereTerrainColumn* cached = nullptr);
PlayerMove playerMove(const Game& game, const Command& command, double scale, const Footing& footing);
bool awaitsGround(const Game& game);
void resolveOverlap(Game& game);
SphereStart findSphereStart(const sim::SphereWorld& sphere, const std::optional<std::array<double, 2>>& wish,
                            double floorMeters = WorldFloor, core::Workers* workers = nullptr,
                            const std::optional<geometry::Vec3>& landingSphere = std::nullopt);

} // namespace derivean
