#pragma once

#include "stratified-continuum/schema/StratifiedCompilationColumnInput.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

// Extracts physics-only stratified column boundary conditions from authoritative planetary and 16 m mesoscale
// stratified relief for compiling a StratifiedMatterVolumeTile without leaking named geological entities into
// @engine/src/stratified-continuum.
[[nodiscard]] stratifiedContinuum::StratifiedCompilationColumnInput sampleStratifiedContinuumColumnInput(
    const PlanetarySurfaceRelief& planetary, const glm::dvec3& unitDirection, double filterWidthMeters,
    std::uint32_t& triangleHintInOut) noexcept;

} // namespace derivean::engine::surfaceExplorer
