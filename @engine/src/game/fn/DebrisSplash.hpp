#pragma once

#include "game/type/Game.hpp"

namespace derivean {

struct DebrisSplash {
    Position contact;
    double energy;
};

std::optional<DebrisSplash> findDebrisSplash(Game& game, const DebrisBody& body,
                                           const Pose& pose, Position lo, Position hi, double step);

} // namespace derivean
