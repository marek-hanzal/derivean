#pragma once

#include "planet-surface/schema/VolumetricCloudNoiseData.hpp"

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::render::world {

// Builds deterministic tileable 3D Perlin-Worley cloud noise volumes on demand so callers can upload to GPU and
// immediately release the 2.29 MiB CPU staging buffers instead of retaining a permanent static process singleton.
// (Perlin 2002; Worley 1996; Jarzynski & Olano 2020; Schneider & Vos 2015 — see docs/credits.md).
[[nodiscard]] VolumetricCloudNoiseData buildVolumetricCloudNoiseData(core::WorkQueue* workQueue = nullptr);

} // namespace derivean::render::world
