#pragma once

#include "world-terrain/fn/TerrainColumn.hpp"
#include "world-terrain/schema/TerrainRift.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::world {

// Volume removed per metre of strike. The slot below the lower lip
// is a trapezoid. Above it only the high side loses its step.
[[nodiscard]] inline double riftOpeningSquareMeters(const TerrainRift& rift) noexcept {
    return (rift.halfMouthMeters + rift.halfBaseMeters) * rift.overlapMeters +
           2. * rift.halfMouthMeters * std::abs(rift.halfStepMeters);
}

[[nodiscard]] inline double riftHalfWidthMeters(const TerrainRift& rift) noexcept {
    return rift.halfMouthMeters + rift.flankWidthMeters;
}

[[nodiscard]] inline double riftLipMeters(const TerrainRift& rift, double transverseMeters) noexcept {
    const double lift = riftOpeningSquareMeters(rift) / rift.flankWidthMeters;
    return lift + (transverseMeters < 0. ? -rift.halfStepMeters : rift.halfStepMeters);
}

// Similar cross sections close linearly at each tip. Multiplying both
// transverse distance and equivalent height by k multiplies every area
// by k², including the volume displaced into the flanks.
[[nodiscard]] inline double riftSectionScale(const TerrainRift& rift, double alongMeters) noexcept {
    const double remaining = rift.halfLengthMeters - std::abs(alongMeters);
    if (remaining <= 0.) {
        return 0.;
    }
    return remaining >= rift.tipLengthMeters ? 1. : remaining / rift.tipLengthMeters;
}

// Return equivalent offsets, including the volume displaced into both
// flanks. Their triangular cross sections recover the entire opening.
[[nodiscard]] inline TerrainColumn riftSection(const TerrainRift& rift, double transverseMeters) noexcept {
    const double distance = std::abs(transverseMeters);
    if (distance >= riftHalfWidthMeters(rift)) {
        return {};
    }
    const double floor = -std::abs(rift.halfStepMeters) - rift.overlapMeters;
    if (distance < rift.halfMouthMeters) {
        return {.surfaceHeightMeters = floor, .faultMarkerIndex = rift.markerIndex};
    }
    const double inward = distance - rift.halfMouthMeters;
    const double top = riftLipMeters(rift, transverseMeters) * (1. - inward / rift.flankWidthMeters);
    if (distance >= rift.halfBaseMeters) {
        return {.surfaceHeightMeters = top, .faultMarkerIndex = rift.markerIndex};
    }
    const double remaining = (rift.halfBaseMeters - distance) / (rift.halfBaseMeters - rift.halfMouthMeters);
    return {top, floor, floor + remaining * rift.overlapMeters, rift.markerIndex};
}

// Only the untapered reach carries the channel. The stock owner limits
// fill + gap + roof to the low lip before publishing the equivalent heights.
[[nodiscard]] inline TerrainColumn riftSection(const TerrainRift& rift, double transverseMeters,
                                               const LavaChannel& lava) noexcept {
    auto section = riftSection(rift, transverseMeters);
    if (std::abs(transverseMeters) >= rift.halfMouthMeters) {
        if (hasTerrainGap(section)) {
            const double clearance = section.ceilingHeightMeters - section.floorHeightMeters;
            section.undercutLavaThicknessMeters = std::min(clearance, lava.fillMeters);
            section.floorHeightMeters = lava.fillMeters >= clearance ? section.ceilingHeightMeters
                                                                     : section.floorHeightMeters + lava.fillMeters;
        }
        return section;
    }

    const double floor = section.surfaceHeightMeters + lava.fillMeters;
    section.surfaceHeightMeters = floor;
    section.surfaceLavaThicknessMeters = lava.fillMeters;
    if (lava.fillMeters >= rift.overlapMeters && lava.roofMeters > 0.) {
        const double ceiling = floor + lava.gapMeters;
        section.surfaceHeightMeters = ceiling + lava.roofMeters;
        section.surfaceLavaThicknessMeters += lava.roofMeters;
        if (ceiling > floor) {
            section.floorHeightMeters = floor;
            section.ceilingHeightMeters = ceiling;
        }
    }
    return section;
}

} // namespace derivean::world
