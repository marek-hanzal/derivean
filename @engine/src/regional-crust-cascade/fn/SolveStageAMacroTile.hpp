#pragma once

#include "regional-crust-cascade/schema/RegionalCrustSourceView.hpp"
#include "regional-crust-cascade/schema/RegionalCrustTile.hpp"
#include "regional-crust-cascade/schema/RegionalCrustTileKey.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstdint>

namespace derivean::engine::regionalCrustCascade {

// Solves one world-fixed Stage A (Macro-Regional, ~65.5 km @ ~256 m, 304 x 304) tile strictly from committed L_surface
// CrustalSurfaceState fields and authoritative macro/Band-0 impact craters using coupled dry continuum PDEs
// (Turcotte & Schubert 2014 flexural buckling, Anderson 1951 conjugate fault-block localization, Roering et al. 1999
// conservative dry hillslope transport, and Huppert 1982 material-agnostic gravity-current terrace relaxation).
[[nodiscard]] RegionalCrustTile solveStageAMacroTile(const RegionalCrustSourceView& sourceView,
                                                     const RegionalCrustTileKey& tileKey,
                                                     std::uint32_t faceGridResolution,
                                                     core::WorkQueue* workQueue = nullptr);

} // namespace derivean::engine::regionalCrustCascade
