#pragma once

namespace derivean::engine::surfaceExplorer {

// Horizontal columns follow the eighth-metre surface grid. Only height uses sixteenths.
inline constexpr int surfaceVoxelLayersPerMeter = 16;
inline constexpr double surfaceVoxelHeightMeters = 1.0 / surfaceVoxelLayersPerMeter;

} // namespace derivean::engine::surfaceExplorer
