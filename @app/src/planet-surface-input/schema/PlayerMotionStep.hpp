#pragma once

#include "surface-motion/fn/AdvanceSurfaceMotion.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <cstdint>
#include <memory>

namespace derivean::application {

struct PlayerMotionStep {
    std::shared_ptr<const engine::surfaceExplorer::SurfaceRelief> terrain;
    double planetRadiusMeters;
    std::uint64_t placementRevision;
    engine::surfaceExplorer::SurfaceExplorer explorer;
    engine::surfaceExplorer::SurfaceMotionDraft motion;
    simulation::time::SimulationClock target;
    engine::surfaceExplorer::MotionBoundary boundary;
    simulation::time::SimulationProgress progress = simulation::time::SimulationProgress::Rejected;
};

} // namespace derivean::application
