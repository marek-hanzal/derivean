#pragma once

#include "geometry/type/Vec3.hpp"
#include "geomorphology/type/GeomorphologyContext.hpp"
#include "landform/type/Landform.hpp"

#include <cstdint>

namespace derivean::core { class Workers; }
namespace derivean::grid { struct TriangleSample; }

namespace derivean::geomorphology {

void advanceLandform(AdvanceLandformContext& ctx, core::Workers* workers = nullptr, double stepYears = 0.0,
                     bool runoffAvailable = true);

landform::LandformSample sampleLandform(const landform::Landform& landform, const grid::TriangleSample& coarse,
                                        geometry::Vec3 direction, double footprintM, int32_t coarseFace = -1);

} // namespace derivean::geomorphology
