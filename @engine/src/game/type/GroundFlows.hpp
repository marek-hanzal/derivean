#pragma once

#include "volcanism/type/VolcanicFlow.hpp"

#include <chrono>

namespace derivean {

struct Frame;
struct Game;

struct GroundFlows {
    std::vector<volcanism::VolcanicFlowPatch> pending;
    std::chrono::steady_clock::time_point nextPublication{};
    bool solverReady{true};
    bool waterTerrainDirty{};
    int solverBatch{32};
};

void advanceGroundFlows(Game& game);
float placementContact(const Game& game, geometry::Vec3 ecef);
void projectGroundFlows(const Game& game, Frame& frame);

} // namespace derivean
