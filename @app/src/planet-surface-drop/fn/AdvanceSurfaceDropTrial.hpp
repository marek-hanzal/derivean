#pragma once

#include "planet-surface-drop/schema/SurfaceDropTrial.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

namespace derivean::application {

void startSurfaceDropTrial(SurfaceDropTrial& trial, double gravityMetersPerSecondSquared) noexcept;
[[nodiscard]] bool advanceSurfaceDropTrial(SurfaceDropTrial& trial, double frameSeconds,
    double gravityMetersPerSecondSquared) noexcept;
void placeSurfaceDropTrial(const SurfaceDropTrial& trial, engine::surfaceExplorer::SurfaceRelief& relief) noexcept;

} // namespace derivean::application
