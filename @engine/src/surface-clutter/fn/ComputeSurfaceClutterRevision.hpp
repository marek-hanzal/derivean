#pragma once

#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-clutter/constant/SurfaceClutterConstants.hpp"
#include "surface-clutter/schema/SurfaceClutterTileKey.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/schema/SurfaceFlowFluidKind.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <cmath>
#include <cstdint>
#include <glm/vec2.hpp>

namespace derivean::engine::surfaceClutter {

namespace detail {

[[nodiscard]] inline std::uint64_t mixSurfaceClutterRevisionValue(std::uint64_t accumulator,
                                                                  std::uint64_t value) noexcept {
    std::uint64_t mixed = accumulator ^ (value + 0x9E3779B97F4A7C15ULL + (accumulator << 6U) + (accumulator >> 2U));
    mixed = (mixed ^ (mixed >> 30U)) * 0xBF58476D1CE4E5B9ULL;
    mixed = (mixed ^ (mixed >> 27U)) * 0x94D049BB133111EBULL;
    return mixed ^ (mixed >> 31U);
}

[[nodiscard]] inline std::uint64_t quantizeSignedRevisionMetric(double value, double quantum) noexcept {
    if (!std::isfinite(value) || !(quantum > 0.0)) {
        return 0U;
    }
    return static_cast<std::uint64_t>(std::llround(std::floor(value / quantum)));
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

// Coarse physical state hash for magma/solidified lava flow patches: never keys on per-tick patchRevision so active
// lava does not thrash clutter caches every frame; advances only on coarse solidified growth (>= 25 m^3 / 0.15 m),
// patch relocation, active-flow phase transition, or 2-second buckets while mobile lava advances.
[[nodiscard]] inline std::uint64_t computeSurfaceClutterLavaRevision(
    const surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow) noexcept {
    std::uint64_t hash = 0xF10B45A1A11CE001ULL;
    hash = detail::mixSurfaceClutterRevisionValue(hash, localFlow.worldCrustSeed);
    hash = detail::mixSurfaceClutterRevisionValue(hash, static_cast<std::uint64_t>(localFlow.fluidKind));
    hash = detail::mixSurfaceClutterRevisionValue(hash, localFlow.hasActiveMobileFlow ? 1U : 0U);
    hash = detail::mixSurfaceClutterRevisionValue(
        hash, detail::quantizeSignedRevisionMetric(localFlow.totalSolidifiedVolumeCubicMeters, 25.0));
    hash = detail::mixSurfaceClutterRevisionValue(
        hash, detail::quantizeSignedRevisionMetric(localFlow.peakSolidifiedThicknessMeters, 0.15));
    hash = detail::mixSurfaceClutterRevisionValue(
        hash, detail::quantizeSignedRevisionMetric(localFlow.halfExtentMeters, 2.0));
    hash = detail::mixSurfaceClutterRevisionValue(
        hash, detail::quantizeSignedRevisionMetric(localFlow.centerDirectionUnit.x, 1.0e-4));
    hash = detail::mixSurfaceClutterRevisionValue(
        hash, detail::quantizeSignedRevisionMetric(localFlow.centerDirectionUnit.y, 1.0e-4));
    hash = detail::mixSurfaceClutterRevisionValue(
        hash, detail::quantizeSignedRevisionMetric(localFlow.centerDirectionUnit.z, 1.0e-4));
    if (localFlow.hasActiveMobileFlow) {
        hash = detail::mixSurfaceClutterRevisionValue(
            hash, detail::quantizeSignedRevisionMetric(localFlow.sessionElapsedSeconds, 2.0));
    }
    return hash == 0U ? 1U : hash;
}

// Global base revision across planetary matter, bolide craters, and seismic edits (independent of per-patch lava
// ticks).
[[nodiscard]] inline std::uint64_t computeSurfaceClutterBaseRevision(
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
    return hash == 0U ? 1U : hash;
}

// Per-tile effective revision: unaffected tiles keep baseRevision untouched; only tiles whose chart bounds overlap an
// active magma/solidified flow patch mix in the coarse physical lava revision.
[[nodiscard]] inline std::uint64_t computeSurfaceClutterEffectiveTileRevision(
    const surfaceExplorer::SurfaceRelief& relief, const surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
    const SurfaceClutterTileKey& tileKey, std::uint64_t baseRevision) noexcept {
    if (!doesLocalSurfaceFlowAffectClutter(relief.localFlow.get())) {
        return baseRevision;
    }
    const std::uint8_t clampedTier = tileKey.tier > 0U ? surfaceClutterMacroBoulderTier : surfaceClutterNearDetailTier;
    const double tileSizeMeters = surfaceClutterTileSizesMeters[clampedTier];
    const glm::dvec2 tileOrigin{static_cast<double>(tileKey.tileIndexX) * tileSizeMeters,
                                static_cast<double>(tileKey.tileIndexZ) * tileSizeMeters};
    const glm::dvec2 padding{4.0, 4.0};
    if (!surfaceExplorer::chartBoundsOverlapLocalSurfaceFlow(*relief.localFlow, explorer, radiusMeters,
                                                             tileOrigin - padding,
                                                             tileOrigin + glm::dvec2{tileSizeMeters} + padding)) {
        return baseRevision;
    }
    const std::uint64_t mixed =
        detail::mixSurfaceClutterRevisionValue(baseRevision, computeSurfaceClutterLavaRevision(*relief.localFlow));
    return mixed == 0U ? 1U : mixed;
}

// Combined global clutter revision including coarse physical lava state (never raw per-tick patchRevision).
[[nodiscard]] inline std::uint64_t computeSurfaceClutterRevision(
    const surfaceExplorer::SurfaceRelief& relief) noexcept {
    std::uint64_t hash = computeSurfaceClutterBaseRevision(relief);
    if (doesLocalSurfaceFlowAffectClutter(relief.localFlow.get())) {
        hash = detail::mixSurfaceClutterRevisionValue(hash, computeSurfaceClutterLavaRevision(*relief.localFlow));
    }
    return hash == 0U ? 1U : hash;
}

} // namespace derivean::engine::surfaceClutter
