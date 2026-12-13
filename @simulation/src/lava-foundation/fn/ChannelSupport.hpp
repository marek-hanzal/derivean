#pragma once

#include "lava-foundation/schema/ChannelSupport.hpp"
#include "world-terrain/schema/TerrainRift.hpp"

namespace derivean::simulation::planet {

// Unit strip, simple supports. Divide the centre moment w L² / 8 by the
// section modulus t² / 6 for w = density * gravity * t. See docs/credits.md.
[[nodiscard]] inline bool supportsLavaRoof(const world::TerrainRift& rift, double thicknessMeters,
                                           const ChannelSupport& support) noexcept {
    const double half = rift.halfMouthMeters;
    return half > 0. && thicknessMeters > 0. && support.weightNewtonsPerCubicMeter > 0. &&
           thicknessMeters * support.tensileStrengthPascals >= 3. * support.weightNewtonsPerCubicMeter * half * half;
}

} // namespace derivean::simulation::planet
