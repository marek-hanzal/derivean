#pragma once

#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet-horizon/schema/PlanetHorizon.hpp"

#include <algorithm>
#include <cmath>
#include <optional>

namespace derivean::simulation::astronomy {

[[nodiscard]] inline std::optional<PlanetHorizon> computePlanetHorizon(
    const math::Vector3Double& observerPositionMeters, double planetRadiusMeters) noexcept {
    const double observerDistanceMeters = math::computeVectorLength(observerPositionMeters);
    if (!(observerDistanceMeters > 0.0 && std::isfinite(observerDistanceMeters) && planetRadiusMeters > 0.0 &&
          std::isfinite(planetRadiusMeters))) {
        return std::nullopt;
    }

    // Terrain below the reference sphere keeps its local radial horizon.
    const double horizonCosine = std::min(1.0, planetRadiusMeters / observerDistanceMeters);
    return PlanetHorizon{
        math::scaleVector(observerPositionMeters, 1.0 / observerDistanceMeters),
        -std::sqrt(1.0 - horizonCosine * horizonCosine),
    };
}

} // namespace derivean::simulation::astronomy
