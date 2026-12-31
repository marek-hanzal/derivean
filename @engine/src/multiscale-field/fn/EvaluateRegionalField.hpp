#pragma once

#include "multiscale-field/schema/PlanetaryTruthSample.hpp"
#include "multiscale-field/schema/RegionalFieldSample.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstdint>

namespace derivean::engine::multiscaleField {

// Pure deterministic macro-scale (~20-80 km) structural, belt-envelope, and watershed convergence field evaluator.
[[nodiscard]] RegionalFieldSample evaluateRegionalField(const PlanetaryTruthSample& planetaryTruthSample,
                                                        const core::Vector3Double& surfacePointMeters,
                                                        std::uint64_t planetSeed) noexcept;

} // namespace derivean::engine::multiscaleField
