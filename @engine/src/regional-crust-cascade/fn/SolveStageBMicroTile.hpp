#pragma once

#include "regional-crust-cascade/schema/RegionalCrustSourceView.hpp"
#include "regional-crust-cascade/schema/RegionalCrustTile.hpp"
#include "regional-crust-cascade/schema/RegionalCrustTileKey.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstdint>

namespace derivean::engine::regionalCrustCascade {

// Solves one world-fixed Stage B (Micro-Regional, ~4.1 km @ ~16 m, 304 x 304) tile strictly from its parent Stage A
// tile (exact 16:1 power-of-two nesting) plus authoritative mesoscale craters (40 m - 1,200 m) using Pollard & Aydin
// (1988) conjugate brittle jointing, differential stratigraphic rock competence, and strictly mass-conserving Roering
// et al. (1999) nonlinear dry rockfall & talus transport.
[[nodiscard]] RegionalCrustTile solveStageBMicroTile(const RegionalCrustSourceView& sourceView,
                                                     const RegionalCrustTile& parentStageATile,
                                                     const RegionalCrustTileKey& tileKey,
                                                     std::uint32_t stageBGridResolution,
                                                     core::WorkQueue* workQueue = nullptr);

} // namespace derivean::engine::regionalCrustCascade
