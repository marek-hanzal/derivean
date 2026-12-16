#pragma once

#include "crustal-impacts/schema/ImpactCraterRecord.hpp"
#include "regional-crust-cascade/schema/RegionalCrustSourceView.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::engine::regionalCrustCascade {

struct BoundedSplatCrater {
    simulation::crustalImpacts::ImpactCraterRecord record{};
    std::uint32_t minimumColumn = 0U;
    std::uint32_t maximumColumn = 0U;
    std::uint32_t minimumRow = 0U;
    std::uint32_t maximumRow = 0U;
};

// Deterministically collects all authoritative macro, mesoscale, and optional Stage C micro-scale (4.5-40 m) impact
// craters whose outer ejecta disk overlaps the 304 x 304 regional tile grid, sorted identically regardless of thread
// count or camera route.
[[nodiscard]] std::vector<BoundedSplatCrater> collectBoundedTileImpactCraters(
    const RegionalCrustSourceView& sourceView, std::uint8_t tileFaceIndex, std::uint32_t tileX, std::uint32_t tileY,
    std::uint32_t faceGridResolution, std::span<const std::uint32_t> touchedVoronoiCells, bool includeMacroCraters,
    std::uint32_t beginMesoscaleBand, std::uint32_t endMesoscaleBand, bool includeStageCMicroBands = false);

} // namespace derivean::engine::regionalCrustCascade
