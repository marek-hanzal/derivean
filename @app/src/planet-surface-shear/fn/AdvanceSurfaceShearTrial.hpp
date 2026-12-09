#pragma once

#include "planet-surface-shear/schema/SurfaceShearTrial.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

namespace derivean::application {

[[nodiscard]] SurfaceShearTrial makeSurfaceShearTrial(std::optional<double> fractureAgeSeconds) noexcept;
[[nodiscard]] bool advanceSurfaceShearTrial(SurfaceShearTrial& trial, double frameSeconds) noexcept;
void placeSurfaceShearTrial(const SurfaceShearTrial& trial, engine::surfaceExplorer::SurfaceRelief& relief) noexcept;

} // namespace derivean::application
