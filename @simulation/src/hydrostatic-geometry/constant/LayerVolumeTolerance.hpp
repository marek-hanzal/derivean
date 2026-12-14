#pragma once

namespace derivean::simulation::hydrostatic {
// Keep 40 bits of relative agreement per shell. See docs/hydrostatic-geometry.md.
inline constexpr double relativeLayerVolumeTolerance = 0x1p-40;
} // namespace derivean::simulation::hydrostatic
