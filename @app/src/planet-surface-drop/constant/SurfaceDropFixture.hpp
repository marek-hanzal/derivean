#pragma once

#include "planet-surface-bond/constant/SurfaceLidBondGeometry.hpp"
#include "post-impact-relief/constant/PostImpactPhaseDensity.hpp"

namespace derivean::application {

inline constexpr double surfaceDropVoxelWidthMeters = surfaceLidBondGeometry.centerSpacingMeters;
inline constexpr double surfaceDropClearanceMeters = surfaceLidBondGeometry.faceHeightMeters;
inline constexpr double surfaceDropVoxelMassKilograms = simulation::postImpact::mantleSolidDensityKilogramsPerCubicMeter *
    surfaceDropVoxelWidthMeters * surfaceDropVoxelWidthMeters * surfaceDropClearanceMeters;

} // namespace derivean::application
