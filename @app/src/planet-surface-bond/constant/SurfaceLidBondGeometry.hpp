#pragma once

#include "post-impact-lid-bond/schema/LidBondGeometry.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-voxel-box/constant/SurfaceFixtureLayerHeight.hpp"

namespace derivean::application {

inline constexpr simulation::postImpact::LidBondGeometry surfaceLidBondGeometry{
    1.0 / engine::surfaceExplorer::surfaceCellsPerMeter, engine::surfaceExplorer::surfaceFixtureLayerHeightMeters};

} // namespace derivean::application
