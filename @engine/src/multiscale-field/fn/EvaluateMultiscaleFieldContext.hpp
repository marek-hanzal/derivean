#pragma once

#include "multiscale-field/schema/MultiscaleFieldContext.hpp"
#include "multiscale-field/schema/PlanetaryTruthSample.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstdint>

namespace derivean::engine::multiscaleField {

// Evaluates the flat Regional -> Meso -> Site multiscale field context on-demand at a 3D surface point.
[[nodiscard]] MultiscaleFieldContext evaluateMultiscaleFieldContext(const PlanetaryTruthSample& planetaryTruthSample,
                                                                    const core::Vector3Double& surfacePointMeters,
                                                                    std::uint64_t planetSeed) noexcept;

} // namespace derivean::engine::multiscaleField
