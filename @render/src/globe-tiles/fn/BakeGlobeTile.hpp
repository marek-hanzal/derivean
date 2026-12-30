#pragma once

#include "globe-tiles/schema/BakedGlobeTileData.hpp"
#include "globe-tiles/schema/GlobeTileKey.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"

#include <cstdint>
#include <stop_token>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::render::world {

// Evaluates authoritative 3D planetary terrain (T3A + T3B + T3C + USGS geological optics + solidified basalt +
// Nyquist-filtered impact craters + Pope-Fry orbital ocean & Perovich sea-ice) across a 128x128 cubed-sphere tile.
[[nodiscard]] BakedGlobeTileData bakeGlobeTile(
    const engine::surfaceExplorer::AuthoritativeCrustalReliefData& authoritativeRelief, const GlobeTileKey& tileKey,
    std::uint64_t sourceRevision, double meanSurfaceRadiusMeters, core::WorkQueue* workQueue = nullptr,
    std::stop_token cancellation = {});

} // namespace derivean::render::world
