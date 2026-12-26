#pragma once

#include "surface-detail-textures/schema/SurfaceDetailTextureData.hpp"

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::render::world {

// Returns the immutable, deterministic, process-cached 7-layer 512x512 mipmapped geological micro-detail texture
// arrays with periodic 8-direction horizon cavity AO and Toksvig (2005) mipmap normal variance (docs/credits.md).
[[nodiscard]] const SurfaceDetailTextureData& acquireSharedSurfaceDetailTextureData(
    core::WorkQueue* workQueue = nullptr);

} // namespace derivean::render::world
