#pragma once

#include "regional-crust-cascade/schema/RegionalCrustSourceView.hpp"
#include "regional-crust-cascade/schema/RegionalCrustTile.hpp"
#include "regional-crust-cascade/schema/RegionalCrustTileKey.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstdint>

namespace derivean::engine::regionalCrustCascade {

// Solves one world-fixed Stage C outcrop-scale tile (~512 m core @ ~2.0 m/cell + 24-cell halo = 304 x 304) nested 8:1
// inside its solved parent Stage B tile. Applies thermal contraction polygonal jointing (Goehring, Mahadevan & Morris
// 2009), sub-40 m micro-impact bombardment (Neukum et al. 2001), two-layer cohesive Culmann/Roering hillslope sorting,
// optional thermo-viscous solidification crusting, and power-conserving micro-channel radiant focusing.
// Strictly deterministic across thread counts (1T == 4T bitwise identical) with < 1 mm tile seams.
[[nodiscard]] RegionalCrustTile solveStageCOutcropTile(const RegionalCrustSourceView& sourceView,
                                                       const RegionalCrustTile& parentStageBTile,
                                                       const RegionalCrustTileKey& tileKey,
                                                       std::uint32_t stageCGridResolution,
                                                       core::WorkQueue* workQueue = nullptr);

} // namespace derivean::engine::regionalCrustCascade
