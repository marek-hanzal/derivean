#pragma once

#include "planet-surface/schema/VolumetricCloudNoiseData.hpp"

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::render::world {

// Returns the immutable, deterministic, process-cached tileable 3D Perlin-Worley cloud noise volumes
// (Perlin 2002; Worley 1996; Jarzynski & Olano 2020; Schneider & Vos 2015 — see docs/credits.md).
[[nodiscard]] const VolumetricCloudNoiseData& acquireSharedVolumetricCloudNoiseData(
    core::WorkQueue* workQueue = nullptr);

} // namespace derivean::render::world
