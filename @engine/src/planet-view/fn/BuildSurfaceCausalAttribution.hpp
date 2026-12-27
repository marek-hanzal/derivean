#pragma once

#include "planet-run/schema/Snapshot.hpp"
#include "planet-view/schema/SurfaceCausalAttribution.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <optional>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::planetView {

// Evaluates complete authoritative causal point attribution for an occupied non-core surface direction from committed
// PlanetColumns, cached AuthoritativeCrustalReliefData, multiscale landforms, and geological optics.
[[nodiscard]] std::optional<SurfaceCausalAttribution> buildSurfaceCausalAttribution(
    const planetRun::Snapshot& snapshot, const core::Vector3Double& unitDirection,
    core::WorkQueue* workQueue = nullptr) noexcept;

} // namespace derivean::engine::planetView
