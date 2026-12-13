#pragma once
#include "world-frame/schema/MaterialFrame.hpp"

namespace derivean::world {

// The origin bisects the two top edge midpoints. Axes are normal (first to second),
// strike (up cross normal) and up. Depth runs down. Offsets are second minus first.
// Smooth parallel walls have no shear dilation or residual aperture (Stefansson et al.,
// equations 29, 32 and 33 with zero dilation angle and reference aperture).
// Both sides retain their existing material owners and all balance counts.
struct FaultSection {
    MaterialFrame frame{};
    double lengthMeters{};
    double depthMeters{};
    double openingMeters{};
    double strikeSlipMeters{};
    double verticalSlipMeters{};
};

} // namespace derivean::world
