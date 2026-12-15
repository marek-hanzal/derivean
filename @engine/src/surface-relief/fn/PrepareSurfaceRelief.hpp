#pragma once

#include "planet-run/schema/Snapshot.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <memory>

namespace derivean::engine::surfaceExplorer {

// Builds or reuses immutable Voronoi-sphere surface relief, temperatures, and matte material albedos
// from the committed planetary snapshot.
[[nodiscard]] std::shared_ptr<const SurfaceRelief> prepareSurfaceRelief(
    const planetRun::Snapshot& snapshot, const std::shared_ptr<const SurfaceRelief>& previous = {});

} // namespace derivean::engine::surfaceExplorer
