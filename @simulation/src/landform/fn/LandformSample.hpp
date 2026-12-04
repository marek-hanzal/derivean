#pragma once

#include "geometry/type/Vec3.hpp"
#include "landform/type/Landform.hpp"

#include <cstdint>

namespace derivean::grid { struct TriangleSample; }

namespace derivean::landform {

LandformLayers sampleLandformLayers(const Landform& landform, const grid::TriangleSample& coarse,
                                    int32_t coarseFace = -1);

void addBroadLandformRelief(const Landform& landform, const grid::TriangleSample& coarse,
                            geometry::Vec3 direction, double footprintM, int32_t coarseFace,
                            LandformSample& sample);

} // namespace derivean::landform
