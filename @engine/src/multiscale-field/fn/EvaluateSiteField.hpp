#pragma once

#include "multiscale-field/schema/MesoFieldSample.hpp"
#include "multiscale-field/schema/PlanetaryTruthSample.hpp"
#include "multiscale-field/schema/RegionalFieldSample.hpp"
#include "multiscale-field/schema/SiteFieldSample.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstdint>

namespace derivean::engine::multiscaleField {

// Pure deterministic site-scale (~0.2-2 km) local outcrop, rim, footslope apron, bench, and shoreline field evaluator.
[[nodiscard]] SiteFieldSample evaluateSiteField(const PlanetaryTruthSample& planetaryTruthSample,
                                                const RegionalFieldSample& regionalFieldSample,
                                                const MesoFieldSample& mesoFieldSample,
                                                const core::Vector3Double& surfacePointMeters,
                                                std::uint64_t planetSeed) noexcept;

} // namespace derivean::engine::multiscaleField
