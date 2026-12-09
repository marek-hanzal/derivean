#pragma once

#include "planet-surface-shear/schema/SurfaceShearTrial.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "viscous-momentum-exchange/schema/ViscousMomentumFace.hpp"

namespace derivean::application {

[[nodiscard]] SurfaceShearTrial makeSurfaceShearTrial(std::optional<double> fractureAgeSeconds) noexcept;
void startSurfaceShearTrial(SurfaceShearTrial& trial, SurfaceShearRun run) noexcept;
[[nodiscard]] simulation::viscousMomentumExchange::ViscousMomentumFace readSurfaceShearFace(const SurfaceShearTrial& trial) noexcept;
[[nodiscard]] bool advanceSurfaceShearTrial(SurfaceShearTrial& trial, double frameSeconds) noexcept;
void placeSurfaceShearTrial(const SurfaceShearTrial& trial, engine::surfaceExplorer::SurfaceRelief& relief) noexcept;

} // namespace derivean::application
