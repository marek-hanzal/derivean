#pragma once

#include "multiscale-field/schema/PlanetaryTruthSample.hpp"
#include "multiscale-field/schema/PreservedImpactBasinSample.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstdint>

namespace derivean::engine::multiscaleField {

// Evaluates sparse preserved impact structures (5-36 km diameter) surviving exclusively on arid,
// subaerial, low-orogeny stable continental shields via a Voronoi-free hashed cubed-sphere query (Melosh 1989).
[[nodiscard]] PreservedImpactBasinSample evaluatePreservedImpactBasin(const PlanetaryTruthSample& planetaryTruthSample,
                                                                      const core::Vector3Double& surfacePointMeters,
                                                                      const core::Vector3Double& unitSphereDirection,
                                                                      double orogenicBeltEnvelope,
                                                                      std::uint64_t planetSeed) noexcept;

} // namespace derivean::engine::multiscaleField
