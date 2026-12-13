#pragma once

#include "planet-surface-input/schema/PlayerTerrainInterval.hpp"
#include "surface-motion/fn/AdvanceSurfaceMotion.hpp"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <vector>

namespace derivean::application {

struct PlayerMotionStep {
    std::shared_ptr<const engine::surfaceExplorer::SurfaceRelief> terrain;
    double planetRadiusMeters;
    std::uint64_t placementRevision;
    engine::surfaceExplorer::SurfaceExplorer explorer;
    engine::surfaceExplorer::SurfaceMotionDraft motion;
    simulation::time::SimulationClock target;
    engine::surfaceExplorer::MotionBoundary boundary;
    std::vector<PlayerTerrainInterval> terrainHistory{};
    std::size_t completedIntervals = 0;
    simulation::time::SimulationProgress progress = simulation::time::SimulationProgress::Rejected;
};

} // namespace derivean::application
