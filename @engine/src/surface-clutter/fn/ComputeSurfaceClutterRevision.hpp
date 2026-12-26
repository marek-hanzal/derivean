#pragma once

#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/schema/SurfaceFlowFluidKind.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <cstdint>

namespace derivean::engine::surfaceClutter {

namespace detail {

[[nodiscard]] inline std::uint64_t mixSurfaceClutterRevisionValue(std::uint64_t accumulator,
                                                                  std::uint64_t value) noexcept {
    std::uint64_t mixed = accumulator ^ (value + 0x9E3779B97F4A7C15ULL + (accumulator << 6U) + (accumulator >> 2U));
    mixed = (mixed ^ (mixed >> 30U)) * 0xBF58476D1CE4E5B9ULL;
    mixed = (mixed ^ (mixed >> 27U)) * 0x94D049BB133111EBULL;
    return mixed ^ (mixed >> 31U);
}

} // namespace detail

// Returns true only when localFlow carries magma or solidified lava crust that can bury, melt, or re-ground clutter;
// returns false for animated liquid ocean water patches so wave ticks never thrash the clutter tile cache.
[[nodiscard]] inline bool doesLocalSurfaceFlowAffectClutter(
    const surfaceExplorer::LocalSurfaceFlowSnapshot* localFlow) noexcept {
    return localFlow != nullptr && surfaceExplorer::hasValidLocalSurfaceFlowSnapshot(*localFlow) &&
           (localFlow->fluidKind == surfaceExplorer::SurfaceFlowFluidKind::Magma ||
            localFlow->peakSolidifiedThicknessMeters > 1.0e-4);
}

// Computes the deterministic cache-invalidation revision for surface clutter tiles and Jolt clutter collision bodies
// across planetary matter revisions, live bolide crater edits, live seismic edits, and solidifying/magma flow patches.
[[nodiscard]] inline std::uint64_t computeSurfaceClutterRevision(
    const surfaceExplorer::SurfaceRelief& relief) noexcept {
    std::uint64_t hash = 0x6A09E667F3BCC909ULL;
    hash = detail::mixSurfaceClutterRevisionValue(hash, relief.baseRevision);
    hash = detail::mixSurfaceClutterRevisionValue(hash, relief.sourceRunIdentity);
    hash = detail::mixSurfaceClutterRevisionValue(hash, relief.sourceMatterRevision);
    if (relief.planetaryCells != nullptr) {
        const auto& planetary = *relief.planetaryCells;
        hash = detail::mixSurfaceClutterRevisionValue(hash, planetary.planetSeed);
        hash = detail::mixSurfaceClutterRevisionValue(hash, planetary.sourceRunIdentity);
        hash = detail::mixSurfaceClutterRevisionValue(hash, planetary.sourceMatterRevision);
        hash = detail::mixSurfaceClutterRevisionValue(hash, planetary.sourceCrustalSurfaceRevision);
    }
    if (surfaceBolides::hasActiveLiveBolideCraters(relief.liveBolideCraters.get())) {
        hash = detail::mixSurfaceClutterRevisionValue(hash, 0xB011DE01ULL);
        hash = detail::mixSurfaceClutterRevisionValue(hash, relief.liveBolideCraters->ledgerRevision);
        hash = detail::mixSurfaceClutterRevisionValue(
            hash, static_cast<std::uint64_t>(relief.liveBolideCraters->craters.size()));
        hash = detail::mixSurfaceClutterRevisionValue(
            hash, static_cast<std::uint64_t>(relief.liveBolideCraters->depositedVoxelPatches.size()));
    }
    if (relief.liveSeismicEdits != nullptr &&
        (seismicMechanics::hasActiveLiveSeismicEdits(relief.liveSeismicEdits.get()) ||
         relief.liveSeismicEdits->ledgerRevision != 0U)) {
        hash = detail::mixSurfaceClutterRevisionValue(hash, 0x5E1531C1ULL);
        hash = detail::mixSurfaceClutterRevisionValue(hash, relief.liveSeismicEdits->ledgerRevision);
        hash = detail::mixSurfaceClutterRevisionValue(
            hash, static_cast<std::uint64_t>(relief.liveSeismicEdits->fissures.size()));
        hash = detail::mixSurfaceClutterRevisionValue(
            hash, static_cast<std::uint64_t>(relief.liveSeismicEdits->rockfallCarves.size()));
        hash = detail::mixSurfaceClutterRevisionValue(
            hash, static_cast<std::uint64_t>(relief.liveSeismicEdits->depositedTalusPatches.size()));
    }
    if (doesLocalSurfaceFlowAffectClutter(relief.localFlow.get())) {
        hash = detail::mixSurfaceClutterRevisionValue(hash, 0xF10B45A1ULL);
        hash = detail::mixSurfaceClutterRevisionValue(hash, relief.localFlow->patchRevision);
    }
    return hash == 0U ? 1U : hash;
}

} // namespace derivean::engine::surfaceClutter
