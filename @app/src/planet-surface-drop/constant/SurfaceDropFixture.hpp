#pragma once

#include "post-impact-relief/constant/PostImpactPhaseDensity.hpp"
#include "post-impact-lid-bond/schema/LidBondGeometry.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"

namespace derivean::application {

inline constexpr double surfaceDropVoxelWidthMeters = 1.0 / engine::surfaceExplorer::surfaceCellsPerMeter;
inline constexpr double surfaceDropClearanceMeters = engine::surfaceExplorer::surfaceVoxelHeightMeters;
inline constexpr simulation::postImpact::LidBondGeometry surfaceLedgeBondGeometry{surfaceDropVoxelWidthMeters, surfaceDropClearanceMeters};
inline constexpr double surfaceDropVoxelMassKilograms = simulation::postImpact::mantleSolidDensityKilogramsPerCubicMeter *
    surfaceDropVoxelWidthMeters * surfaceDropVoxelWidthMeters * surfaceDropClearanceMeters;

} // namespace derivean::application
