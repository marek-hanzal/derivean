#pragma once

#include "multiscale-field/schema/MesoFieldSample.hpp"
#include "multiscale-field/schema/PlanetaryTruthSample.hpp"
#include "multiscale-field/schema/RegionalFieldSample.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstdint>

namespace derivean::engine::multiscaleField {

// Pure deterministic mesoscale (~2-15 km) zero-mean ridge, slope, valley, escarpment, and drainage skeleton evaluator.
[[nodiscard]] MesoFieldSample evaluateMesoField(const PlanetaryTruthSample& planetaryTruthSample,
                                                const RegionalFieldSample& regionalFieldSample,
                                                const core::Vector3Double& surfacePointMeters,
                                                std::uint64_t planetSeed) noexcept;

} // namespace derivean::engine::multiscaleField
