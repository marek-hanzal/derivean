#pragma once


#include "frame/presentation/type/WorldPresentation.hpp"
#include "world/type/SimulationWorldState.hpp"

namespace derivean::application::frame {

WorldPresentation prepareWorldPresentation(
    const engine::world::SimulationWorldState& worldState,
    float swapchainAspect
);

} // namespace derivean::application::frame
