#pragma once

#include "multiscale-field/schema/PlanetaryCirculationWindSample.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstdint>

namespace derivean::engine::multiscaleField {

// Evaluates deterministic planetary surface wind circulation from the three-cell (Hadley / Ferrel / Polar)
// Coriolis band structure with smooth planetary-scale Rossby wave deflection (Holton & Hakim 2013; Vallis 2017).
[[nodiscard]] PlanetaryCirculationWindSample evaluatePlanetaryCirculationWind(
    const core::Vector3Double& unitSphereDirection, std::uint64_t planetSeed,
    double planetaryRotationSign = 1.0) noexcept;

} // namespace derivean::engine::multiscaleField
