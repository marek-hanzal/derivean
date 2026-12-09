#pragma once

#include "post-impact-relief/constant/PostImpactPhaseDensity.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"

namespace derivean::application {

inline constexpr double surfaceDropVoxelWidthMeters = 1.0 / engine::surfaceExplorer::surfaceCellsPerMeter;
inline constexpr double surfaceDropClearanceMeters = engine::surfaceExplorer::surfaceVoxelHeightMeters;
inline constexpr double surfaceDropBondAreaSquareMeters = surfaceDropVoxelWidthMeters * surfaceDropClearanceMeters;
inline constexpr double surfaceDropVoxelMassKilograms = simulation::postImpact::mantleSolidDensityKilogramsPerCubicMeter *
    surfaceDropVoxelWidthMeters * surfaceDropBondAreaSquareMeters;

} // namespace derivean::application
