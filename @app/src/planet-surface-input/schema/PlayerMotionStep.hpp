#pragma once

#include "surface-motion/fn/AdvanceSurfaceMotion.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <memory>

namespace derivean::application {

struct PlayerMotionStep {
    std::shared_ptr<const engine::surfaceExplorer::SurfaceRelief> terrain;
    engine::surfaceExplorer::SurfaceExplorer origin;
    engine::surfaceExplorer::SurfaceMotionDraft motion;
    simulation::time::SimulationClock target;
    engine::surfaceExplorer::MotionBoundary boundary;
    engine::surfaceExplorer::SurfaceExplorer explorer = origin;
    simulation::time::SimulationProgress progress = simulation::time::SimulationProgress::Rejected;
};

} // namespace derivean::application
