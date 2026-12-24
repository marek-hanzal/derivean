#pragma once

#include <cstdint>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

// Compact per-border t = 0 ambient ocean wave exposure [0, 1] and unperturbed mobile depth [m] along all four
// cardinal borders (West=0, East=1, North=2, South=3; 4 * gridSideCells entries) so coupled seam initialization
// stays strictly exposure-masked and consistent with unperturbed t = 0 depths across hot and archived tiles.
struct TileBorderAmbientWaveState {
    std::uint32_t gridSideCells = 0U;
    std::vector<float> initialBorderWaveExposureFraction;
    std::vector<double> initialBorderUnperturbedDepthMeters;
};

} // namespace derivean::engine::surfaceFlowPatch
