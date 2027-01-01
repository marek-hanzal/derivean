#pragma once

#include "vector/schema/Vector3Double.hpp"

namespace derivean::engine::multiscaleField {

// Deterministic planetary surface wind circulation sample derived from the three-cell
// (Hadley / Ferrel / Polar) Coriolis band structure and planetary-scale Rossby wave deflection.
struct PlanetaryCirculationWindSample {
    core::Vector3Double prevailingWindTangent{1.0, 0.0, 0.0};
    double prevailingWindEastComponent = 0.0;
    double prevailingWindNorthComponent = 0.0;
    double prevailingWindSpeedMetersPerSecond = 0.0;

    bool operator==(const PlanetaryCirculationWindSample&) const = default;
};

} // namespace derivean::engine::multiscaleField
