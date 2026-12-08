#pragma once

#include "surface/visibility/type/ResidentSurfaceRenderFrame.hpp"
#include "world/type/SimulationWorldState.hpp"

namespace derivean::render::world {

ResidentSurfaceRenderFrame transformResidentSurfaceRenderFrame(
    const engine::world::SimulationWorldState& worldState,
    const glm::mat4& viewProjectionMatrix,
    const glm::vec3& cameraPositionMeters,
    bool isOrbitalGlobe
) noexcept;

} // namespace derivean::render::world
